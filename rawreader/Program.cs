// fastdia-raw: reads a Thermo .raw file with Thermo's RawFileReader and writes its MS1 and MS2 spectra to standard
// output for fastdia (src/thermo_raw.cpp starts it and reads the stream; no mzML file in between).
//
//   fastdia-raw [--threads N] FILE.raw > stream              spectra for a search, format below
//   fastdia-raw --full [--threads N] FILE.raw > stream       spectra for an mzML file (src/convert.cpp)
//   fastdia-raw --version | --about
//
// Stream for a search (little-endian):
//   8 bytes  "FDRAW001"
//   per spectrum, in scan order:
//     int32 level (1 or 2), float64 RT (minutes), float64 lower and upper isolation edge (0, 0 for MS1),
//     int32 n, n x float32 m/z (ascending), n x float32 intensity
//   end: int32 0, int64 number of spectra written
// Stream for an mzML file: the numbers exactly as Thermo's library gives them, plus the scan details as text.
//   8 bytes  "FDRAW002", text about the run
//   per spectrum: int32 level (1 or 2), text about the scan, int32 n, n x float64 m/z (ascending),
//     n x float64 intensity
//   end: int32 0, int64 number of spectra written
//   text: int32 bytes, then UTF-8 lines "key<tab>value"
// Anything else (messages, errors) goes to standard error; the exit code is 0 only after a complete stream.
//
// Peaks and isolation windows are chosen as ThermoRawFileParser does for mzML (Writer/SpectrumWriter.cs ReadMZData
// and Writer/MzMlSpectrumWriter.cs ConstructPrecursorList; compomics, Apache-2.0, see NOTICE), so a search of the
// .raw file and of its converted mzML see the same numbers.
using System.Buffers.Binary;
using System.Globalization;
using System.Runtime.InteropServices;
using System.Security.Cryptography;
using System.Text;
using System.Xml;
using ThermoFisher.CommonCore.Data;
using ThermoFisher.CommonCore.Data.Business;
using ThermoFisher.CommonCore.Data.FilterEnums;
using ThermoFisher.CommonCore.Data.Interfaces;
using ThermoFisher.CommonCore.RawFileReader;

namespace FastdiaRaw;

internal static class Program
{
    // Required by Thermo's RawFileReader license (3.4).
    private const string Notice =
        "RawFileReader. Copyright © 2016-2026 by Thermo Fisher Scientific, Inc. All rights reserved.";

    private static int Main(string[] args)
    {
        string? path = null;
        bool full = false;
        int threads = Environment.ProcessorCount;
        for (int i = 0; i < args.Length; ++i)
        {
            switch (args[i])
            {
                case "--version":
                case "--about":
                    Console.WriteLine($"fastdia-raw {typeof(Program).Assembly.GetName().Version?.ToString(3)}");
                    Console.WriteLine(Notice);
                    return 0;
                case "--full":
                    full = true;
                    break;
                case "--threads":
                    if (++i >= args.Length || !int.TryParse(args[i], out threads) || threads < 1)
                        return Fail("--threads needs a number of 1 or more");
                    break;
                default:
                    if (path != null) return Fail("one .raw file at a time");
                    path = args[i];
                    break;
            }
        }
        if (path == null) return Fail("usage: fastdia-raw [--full] [--threads N] FILE.raw > stream");
        if (!File.Exists(path)) return Fail($"cannot open {path}");
        try
        {
            using var output = Console.OpenStandardOutput(1 << 20);
            Export(path, threads, full, output);
            output.Flush();
            return 0;
        }
        catch (Exception e)
        {
            while (e is AggregateException && e.InnerException != null) e = e.InnerException;
            return Fail(e.Message);
        }
    }

    private static int Fail(string message)
    {
        Console.Error.WriteLine("fastdia-raw: " + message);
        return 1;
    }

    private static void Export(string path, int threads, bool full, Stream output)
    {
        using IRawFileThreadManager manager = RawFileReaderAdapter.ThreadedFileFactory(path);
        int first, last;
        TrailerField? width;
        using (IRawDataExtended file = Open(manager))
        {
            if (file.IsError) throw new InvalidDataException($"{path} is not a readable Thermo .raw file");
            if (file.InAcquisition) throw new InvalidDataException($"{path} is still being acquired");
            if (file.GetInstrumentCountOfType(Device.MS) == 0)
                throw new InvalidDataException($"{path} has no mass spectrometer data");
            file.SelectInstrument(Device.MS, 1);
            first = file.RunHeaderEx.FirstSpectrum;
            last = file.RunHeaderEx.LastSpectrum;
            width = TrailerField.Find(file, "MS2 Isolation Width:");
            output.Write(full ? "FDRAW002"u8 : "FDRAW001"u8);
            if (full) output.Write(RunText(file, path, first, last));
        }
        long written = 0;
        // Scans are decoded in parallel in blocks and written in scan order, so memory stays bounded.
        int block = Math.Max(256, 64 * threads);
        var records = new byte[]?[block];
        var readers = new ThreadLocal<IRawDataExtended>(() =>
        {
            IRawDataExtended f = Open(manager);
            f.SelectInstrument(Device.MS, 1);
            f.IncludeReferenceAndExceptionData = true;  // keep every peak, as ThermoRawFileParser does
            return f;
        }, trackAllValues: true);
        try
        {
            var options = new ParallelOptions { MaxDegreeOfParallelism = threads };
            for (int start = first; start <= last; start += block)
            {
                int n = Math.Min(block, last - start + 1), s0 = start;
                Parallel.For(0, n, options, i =>
                    records[i] = full ? FullRecord(readers.Value!, s0 + i) : Record(readers.Value!, s0 + i, width));
                for (int i = 0; i < n; ++i)
                {
                    if (records[i] is not { } r) continue;
                    output.Write(r);
                    ++written;
                }
            }
        }
        finally
        {
            foreach (IRawDataExtended f in readers.Values) f.Dispose();
            readers.Dispose();
        }
        Span<byte> end = stackalloc byte[12];
        BinaryPrimitives.WriteInt32LittleEndian(end, 0);
        BinaryPrimitives.WriteInt64LittleEndian(end[4..], written);
        output.Write(end);
    }

    private static IRawDataExtended Open(IRawFileThreadManager manager) => manager.CreateThreadAccessor();

    // One spectrum as bytes, or null for scans fastdia does not use (MS3, neutral loss, ...).
    private static byte[]? Record(IRawDataExtended file, int scanNumber, TrailerField? widthField)
    {
        IScanEvent scanEvent = file.GetScanEventForScanNumber(scanNumber);
        int level = Level(scanEvent);
        if (level == 0) return null;
        double lo = 0, hi = 0;
        if (level == 2)
        {
            IReaction reaction = scanEvent.GetReaction(0);
            double w = widthField?.Read(file, scanNumber) ?? reaction.IsolationWidth;
            double upper = w >= 0 ? w / 2 + reaction.IsolationWidthOffset : 0;
            double lower = w >= 0 ? w - upper : 0;
            lo = reaction.PrecursorMass - lower;
            hi = reaction.PrecursorMass + upper;
        }

        (double[] mz, double[] intensity) = Peaks(file, scanEvent, scanNumber, out _);
        int peaks = mz.Length;
        var record = new byte[32 + 8 * peaks];
        BinaryPrimitives.WriteInt32LittleEndian(record, level);
        BinaryPrimitives.WriteDoubleLittleEndian(record.AsSpan(4), file.RetentionTimeFromScanNumber(scanNumber));
        BinaryPrimitives.WriteDoubleLittleEndian(record.AsSpan(12), lo);
        BinaryPrimitives.WriteDoubleLittleEndian(record.AsSpan(20), hi);
        BinaryPrimitives.WriteInt32LittleEndian(record.AsSpan(28), peaks);
        // Every platform .NET and fastdia support is little-endian.
        Span<float> values = MemoryMarshal.Cast<byte, float>(record.AsSpan(32));
        for (int i = 0; i < peaks; ++i)
        {
            values[i] = (float)mz[i];
            values[peaks + i] = (float)intensity[i];
        }
        return record;
    }

    private static (double[] Mz, double[] Intensity) Peaks(IRawDataExtended file, IScanEvent scanEvent, int scanNumber,
                                                           out Scan scan)
    {
        // Thermo's own centroids where the scan has them, otherwise the scan's peaks, centroided if they are profile.
        scan = Scan.FromFile(file, scanNumber);
        double[] mz = [], intensity = [];
        if (scan.HasCentroidStream)
        {
            mz = scan.CentroidScan.Masses;
            intensity = scan.CentroidScan.Intensities;
        }
        else if (scan.SegmentedScan.PositionCount > 0)
        {
            SegmentedScan s = scanEvent.ScanData == ScanDataType.Profile ? Scan.ToCentroid(scan).SegmentedScan
                                                                         : scan.SegmentedScan;
            mz = s.Positions;
            intensity = s.Intensities;
        }
        if (mz.Length != intensity.Length)
            throw new InvalidDataException($"scan {scanNumber}: m/z and intensity arrays differ in length");
        for (int i = 1; i < mz.Length; ++i)
        {
            if (mz[i] >= mz[i - 1]) continue;
            mz = (double[])mz.Clone();  // Thermo may hand out its cached arrays
            intensity = (double[])intensity.Clone();
            Array.Sort(mz, intensity);
            break;
        }
        return (mz, intensity);
    }

    // Everything an mzML file says about one spectrum, or null for scans fastdia does not use. The values and their
    // text are those ThermoRawFileParser writes (MzMlSpectrumWriter.cs ConstructMSSpectrum).
    private static byte[]? FullRecord(IRawDataExtended file, int scanNumber)
    {
        IScanEvent scanEvent = file.GetScanEventForScanNumber(scanNumber);
        int level = Level(scanEvent);
        if (level == 0) return null;
        (double[] mz, double[] intensity) = Peaks(file, scanEvent, scanNumber, out Scan scan);
        IScanFilter filter = file.GetFilterForScanNumber(scanNumber);
        ScanStatistics stats = file.GetScanStatsForScanNumber(scanNumber);
        var trailer = new Dictionary<string, string>();
        ILogEntryAccess extra = file.GetTrailerExtraInformation(scanNumber);
        for (int i = 0; i < extra.Length; ++i) trailer[extra.Labels[i]] = extra.Values[i].Trim();
        double? Number(string label) =>
            trailer.TryGetValue(label, out string? s) &&
            double.TryParse(s, NumberStyles.Any, CultureInfo.InvariantCulture, out double d) ? d : null;

        var text = new Text();
        text.Add("scan", scanNumber);
        text.Add("rt", file.RetentionTimeFromScanNumber(scanNumber));
        text.Add("polarity", filter.Polarity);
        text.Add("analyzer", filter.MassAnalyzer);
        text.Add("filter", scanEvent);
        text.Add("tic", stats.TIC);
        text.Add("low", stats.LowMass);
        text.Add("high", stats.HighMass);
        text.Add("base mz", scan.HasCentroidStream ? scan.CentroidScan.BasePeakMass : scan.ScanStatistics.BasePeakMass);
        text.Add("base intensity", scan.HasCentroidStream ? scan.CentroidScan.BasePeakIntensity
                                                          : scan.ScanStatistics.BasePeakIntensity);
        if (mz.Length > 0)
        {
            text.Add("first mz", mz[0]);
            text.Add("last mz", mz[^1]);
        }
        text.Add("injection time", Number("Ion Injection Time (ms):"));
        if (trailer.TryGetValue("FAIMS Voltage On:", out string? on) && on.ToLowerInvariant() is "on" or "true" or "yes")
            text.Add("faims cv", Number("FAIMS CV:"));
        if (level == 2)
        {
            IReaction reaction = scanEvent.GetReaction(0);
            double w = Number("MS2 Isolation Width:") ?? reaction.IsolationWidth;
            text.Add("target", reaction.PrecursorMass);
            if (w >= 0)
            {
                double upper = w / 2 + reaction.IsolationWidthOffset;
                text.Add("lower", w - upper);
                text.Add("upper", upper);
            }
            double charge = Number("Charge State:") ?? 0;
            if (charge > 0) text.Add("charge", (int)charge);
            text.Add("ion", SelectedIon(reaction, Number("Monoisotopic M/Z:") ?? 0, w));
            if (Number("Master Scan Number:") is > 0 and var master) text.Add("parent", (int)master);
            if (reaction.CollisionEnergyValid) text.Add("energy", reaction.CollisionEnergy);
            text.Add("activation", reaction.ActivationType);
        }

        byte[] about = text.Bytes();
        var record = new byte[4 + about.Length + 4 + 16 * mz.Length];
        BinaryPrimitives.WriteInt32LittleEndian(record, level);
        about.CopyTo(record, 4);
        int at = 4 + about.Length;
        BinaryPrimitives.WriteInt32LittleEndian(record.AsSpan(at), mz.Length);
        MemoryMarshal.AsBytes(mz.AsSpan()).CopyTo(record.AsSpan(at + 4));
        MemoryMarshal.AsBytes(intensity.AsSpan()).CopyTo(record.AsSpan(at + 4 + 8 * mz.Length));
        return record;
    }

    // The precursor's monoisotopic m/z where the instrument found one inside the isolation window, otherwise the
    // window's target (ThermoRawFileParser, SpectrumWriter.cs CalculateSelectedIonMz).
    private static double SelectedIon(IReaction reaction, double mono, double width)
    {
        double target = reaction.PrecursorMass;
        if (mono <= 0.0001 || Math.Abs(target - mono) <= 0.0001) return target;
        double half = (width < 0.0001 ? reaction.IsolationWidth : width) / 2;
        (double lower, double upper) = half <= 2.0 ? (3.0, 2.5) : (half, half);
        return mono < target - lower || mono > target + upper ? target : mono;
    }

    private static byte[] RunText(IRawDataExtended file, string path, int first, int last)
    {
        var text = new Text();
        InstrumentData instrument = file.GetInstrumentData();
        text.Add("model", instrument.Model);
        text.Add("serial", instrument.SerialNumber);
        text.Add("start", XmlConvert.ToString(file.CreationDate, XmlDateTimeSerializationMode.Utc));
        text.Add("name", Path.GetFileName(path));
        text.Add("folder", Path.GetDirectoryName(Path.GetFullPath(path)));
        int spectra = 0;
        for (int scan = first; scan <= last; ++scan)
        {
            IScanEvent e = file.GetScanEventForScanNumber(scan);
            if (Level(e) == 0) continue;
            ++spectra;
            text.AddOnce("analyzer", e.MassAnalyzer);
            text.AddOnce("source", e.IonizationMode);
        }
        text.Add("spectra", spectra);
        using (FileStream f = File.OpenRead(path)) text.Add("sha1", Convert.ToHexString(SHA1.HashData(f)).ToLowerInvariant());
        return text.Bytes();
    }

    private static int Level(IScanEvent scanEvent) =>
        scanEvent.MSOrder switch { MSOrderType.Ms => 1, MSOrderType.Ms2 => 2, _ => 0 };

    // "key<tab>value" lines; missing values are left out.
    private sealed class Text
    {
        private readonly List<string> lines = [];

        public void Add(string key, object? value)
        {
            string? s = value is IFormattable f ? f.ToString(null, CultureInfo.InvariantCulture) : value?.ToString();
            if (!string.IsNullOrEmpty(s)) lines.Add($"{key}\t{s.ReplaceLineEndings(" ")}\n");
        }

        public void AddOnce(string key, object value)
        {
            if (!lines.Contains($"{key}\t{value}\n")) Add(key, value);
        }

        public byte[] Bytes()
        {
            byte[] utf8 = Encoding.UTF8.GetBytes(string.Concat(lines));
            var b = new byte[4 + utf8.Length];
            BinaryPrimitives.WriteInt32LittleEndian(b, utf8.Length);
            utf8.CopyTo(b, 4);
            return b;
        }
    }

    // A number in the "trailer extra" data the instrument stores with each scan, at the precision it is shown with
    // (ThermoRawFileParser reads the displayed text).
    private sealed record TrailerField(int Index, int Decimals)
    {
        public static TrailerField? Find(IRawDataExtended file, string label)
        {
            HeaderItem[] items = file.GetTrailerExtraHeaderInformation();
            int i = Array.FindIndex(items, h => h.Label.Trim() == label);
            return i < 0 ? null : new TrailerField(i, Math.Clamp(items[i].StringLengthOrPrecision, 0, 15));
        }

        public double? Read(IRawDataExtended file, int scanNumber)
        {
            object? v = file.GetTrailerExtraValue(scanNumber, Index);
            return v switch
            {
                double d => Math.Round(d, Decimals),
                float f => Math.Round((double)f, Decimals),
                string s when double.TryParse(s, out double d) => d,
                _ => null,
            };
        }
    }
}
