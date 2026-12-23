fastdia @VERSION@: library-free (direct-DIA) proteomics search. How to install: [docs/install.md](https://github.com/DeMarcoLab/fastdia/blob/main/docs/install.md).

| System | Double-click installer | Plain download (unpack, run `bin/fastdia`) |
|---|---|---|
| Windows 10/11 (64-bit) | `fastdia-@VERSION@-windows-x64-setup.exe` | `fastdia-@VERSION@-windows-x64.zip` |
| macOS 11+ (Apple silicon and Intel) | `fastdia-@VERSION@-macos-universal.pkg` | `fastdia-@VERSION@-macos-universal.tar.gz` |
| Linux (x86-64, any distribution) | `fastdia-@VERSION@-linux-x86_64.AppImage` (one file, `chmod +x`) | `fastdia-@VERSION@-linux-x86_64.tar.gz` |
| Servers, Slurm (Docker / Apptainer) | `docker pull @IMAGE@:@VERSION@` | `apptainer pull docker://@IMAGE@:@VERSION@` |

After installing, click the **fastdia** icon (Windows desktop/Start menu, Mac Applications, or double-click the
AppImage): fastdia opens in your browser, no commands needed. Every package includes AlphaPeptDeep's pre-trained model (Apache-2.0, converted to fastdia's format; see NOTICE), so
a search needs nothing else: `fastdia predict-lib --fasta human.fasta --out-lib human.fdlib --instrument Exploris480 --nce 28`
once, then `fastdia search --lib human.fdlib --run run1.raw --out report.tsv`. The DIA-NN-predicted library and the
training/comparison helpers still use the source download and its conda environment. The installers are not signed: Windows shows
"Windows protected your PC" (click **More info**, then **Run anyway**), macOS says it cannot verify the developer
(right-click the .pkg and choose **Open**). `SHA256SUMS` lists the checksums of all files.

fastdia is free and open source under the [MIT license](https://github.com/DeMarcoLab/fastdia/blob/main/LICENSE). It is provided "as is", without warranty of any
kind, and you use it at your own risk: the authors are not responsible for how it is used or for any damage or loss
that results from using it.

The packages also contain Thermo Fisher Scientific's RawFileReader, which reads `.raw` files
and has its own license. By downloading, installing or using a package you accept
[these terms](https://github.com/DeMarcoLab/fastdia/blob/main/packaging/THIRD-PARTY-TERMS.txt).
RawFileReader. Copyright © 2016-2026 by Thermo Fisher Scientific, Inc. All rights reserved.
