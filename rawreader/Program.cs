// fastdia-raw: reads a Thermo .raw file with Thermo's RawFileReader and writes its MS1 and MS2 spectra to standard
// output for fastdia (src/thermo_raw.cpp starts it and reads the stream; no mzML file in between).
//
//   fastdia-raw [--threads N] FILE.raw > stream       spectra, format below
//   fastdia-raw --version | --about
//
// Stream (little-endian):
//   8 bytes  "FDRAW001"
//   per spectrum, in scan order:
//     int32 level (1 or 2), float64 RT (minutes), float64 lower and upper isolation edge (0, 0 for MS1),
//     int32 n, n x float32 m/z (ascending), n x float32 intensity
//   end: int32 0, int64 number of spectra written
// Anything else (messages, errors) goes to standard error; the exit code is 0 only after a complete stream.
//
// Peaks and isolation windows are chosen as ThermoRawFileParser does for mzML (Writer/SpectrumWriter.cs ReadMZData
// and Writer/MzMlSpectrumWriter.cs ConstructPrecursorList; compomics, Apache-2.0, see NOTICE), so a search of the
// .raw file and of its converted mzML see the same numbers.
using System.Buffers.Binary;
using System.Runtime.InteropServices;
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
        if (path == null) return Fail("usage: fastdia-raw [--threads N] FILE.raw > stream");
        if (!File.Exists(path)) return Fail($"cannot open {path}");
        try
        {
            using var output = Console.OpenStandardOutput(1 << 20);
            Export(path, threads, output);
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

    private static void Export(string path, int threads, Stream output)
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
        }

        output.Write("FDRAW001"u8);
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
                Parallel.For(0, n, options, i => records[i] = Record(readers.Value!, s0 + i, width));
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
        int level = scanEvent.MSOrder switch { MSOrderType.Ms => 1, MSOrderType.Ms2 => 2, _ => 0 };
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

        // Thermo's own centroids where the scan has them, otherwise the scan's peaks, centroided if they are profile.
        Scan scan = Scan.FromFile(file, scanNumber);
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
