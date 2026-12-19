# Other third-party components in SproutGene

> Windows 0.3.0 请先查阅许可目录根部的 WINDOWS.md。下文的历史构建名称、macOS 路径和工具链仅用于对应平台或历史版本。

This notice supplements the existing Qt/PySide, Primer3 and HTML import notices.
It does not change the license of SproutGene or grant rights to data or code
whose ownership is unconfirmed. Original copyright, permission and warranty
texts are retained in the adjacent directories. Some upstream notice sets are
conservative supersets; a listed build or target dependency is not a claim that
its executable code is present on macOS.

## Python packages and embedded libraries

The macOS build uses CPython 3.11.15 and the following runtime package versions:
annotated-types 0.8.0, anyio 4.15.1, Biopython 1.87, certifi 2026.7.22,
h11 0.16.0, httpcore 1.0.9, httpx 0.28.1, idna 3.18, NetworkX 3.6.1,
NumPy 2.4.6, opencloning-linkml 1.0.0, packaging 26.0, Pillow 12.3.0,
prettytable 3.18.0, Pydantic 2.13.4, pydantic-core 2.46.4,
pydivsufsort 0.0.20, pydna 5.5.16, pyfiglet 0.8.post1,
QDarkStyle 3.2.3, QtPy 2.4.3, regex 2026.7.19, SciPy 1.17.1,
seguid 0.2.1, setuptools 84.0.0, typing-inspection 0.4.2,
typing_extensions 4.16.0, wcwidth 0.8.2, wheel 0.48.0 and xmltodict 1.0.4.
The PyInstaller 6.21.0 bootloader and runtime hooks are included; the whole
PyInstaller development package is not installed inside the application.
PySide6/PySide6 Essentials/PySide6 Addons/shiboken6 6.11.1 are documented by the
separate Qt notice and corresponding-source delivery.

`GeneralPackages` contains the original same-version package licenses, including
NumPy's individual bundled-library notices and setuptools' vendored-package
licenses. `SourceNotices` supplements missing notices using the official PyPI
source archives whose checksums are recorded in the manifests. The SciPy set
includes its bundled-library index and original notices for Qhull, SuperLU,
ARPACK, PROPACK, pocketfft, HiGHS, Boost, uarray, array-api and other upstream
components. `CompilerOutputNotices` retains the fixed Cython/Pythran notices as a
conservative supplement; Cython's original COPYING explicitly states that its
compiled output is not encumbered by Cython license restrictions. This build's BLAS/LAPACK links to the macOS Accelerate framework;
an upstream generic mention of OpenBLAS does not identify an included OpenBLAS
binary. These notices do not endorse SproutGene or validate scientific results.

`PydanticCoreCrates` contains original notices for the fixed source archive's
Cargo.lock dependencies, including build and non-macOS target dependencies.
Crate archives were verified against that lock's registry checksums. The
separately supplied upstream MIT/Apache texts for wit-bindgen-rt originate from
the commit recorded in its published crate. A target-only alternative LGPL
option is not selected merely because a crate offers it alongside MIT.
`Rust` preserves the Rust repository's original MIT/Apache licenses and copyright
notice at the compiler-source identity embedded in the distributed extension.

## QDarkStyle artwork

QDarkStyle code: Copyright (c) 2013–2019 Colin Duquesnoy, MIT.
QDarkStyle images: QDarkStyle (c) 2013–2019 Colin Duquesnoy;
QDarkStyle (c) 2019–2019 Daniel Cosmo Pizetta, Creative Commons Attribution 4.0
International. Project: <https://github.com/ColinDuquesnoy/QDarkStyleSheet>.
License: <https://creativecommons.org/licenses/by/4.0/>.
The original images are redistributed without image modifications; SproutGene
applies its own interface styling. The complete image license, attribution and
warranty terms are in `GeneralPackages/QDarkStyle-3.2.3/.../LICENSE.rst`.

## Pillow, FreeType and JPEG

Pillow/PIL and the image libraries it embeds have separate original notices in
the complete Pillow license. In particular, this build includes FreeType 2.14.3
under the FreeType License alternative. Portions of this software are copyright
© 1996–2026 The FreeType Project (<https://freetype.org/>). All rights reserved.
The complete FTL text is in `Pillow/FreeType-2.14.3-FTL.TXT`.
This software is based in part on the work of the Independent JPEG Group.
These attributions do not imply endorsement.

## seqviz-derived visualization work

Copyright (c) 2019 Lattice Automation. The complete MIT license is in
`Seqviz/LICENSE`; upstream: <https://github.com/Lattice-Automation/seqviz>,
reviewed snapshot fbbf76b. SproutGene adapts color/border values and references
selection, label-overlap and view organization in its Python visualization
code. This acknowledgement does not classify every line of the affected files
as copied, nor present adapted expression as wholly original.

## REBASE

The notice in `REBASE/NOTICE.md` identifies the actual historical REBASE data
used by Biopython 1.87, gives the original attribution and references, and states
that users are not charged for REBASE data. REBASE is a free, independent resource.

## Independently counted reference CDS statistics

`IndependentCodonData/NOTICE.md` credits the fixed NCBI RefSeq/INSDC, SGD and
Love et al. input sources, their specific annotation identities and policies.
The frequencies are independently calculated with documented filtering and
denominators; they are not copied or fitted Kazusa values. The upstream sequence
files are not distributed inside the application. SGD attribution and applicable
CC BY 4.0 conditions are retained, and the MIT/Love dataset's CC0 statement is
kept within its actual data scope. This notice does not put all NCBI publications,
images or submitters' rights in the public domain, endorse SproutGene, or validate
any experimental expression prediction. The candidate that predates this change
does not by itself demonstrate that the new data are shipped.

## Python's additional native libraries

`PythonRuntime` provides the original notices from the exact CPython/Conda build
packages for OpenSSL, Expat, libffi, SQLite, Tcl/Tk, bzip2, zlib and XZ.
Their package-wide metadata is not applied indiscriminately to every file:
the liblzma component is under 0BSD; XZ's unrelated GPL command-line scripts
are not identified as included merely because they are in its source package.
Tcl/Tk also supplies the retained demonstration-image notices.

## GNU scientific runtime libraries

SciPy supplies libgfortran.5.dylib and libgcc_s.1.1.dylib under GPL-3.0-or-later
with GCC Runtime Library Exception 3.1, and libquadmath.0.dylib under
LGPL-2.1-or-later. Their complete license/exception texts are retained in the
SciPy wheel license; see also `GNU_Scientific_Runtime.md`.
The GCC exception is not a blanket exemption for distributing the libraries
themselves and does not replace libquadmath's separate conditions. An exact
corresponding-source delivery for these binary libraries must be established
before a commercial distribution is represented as cleared. Existing Qt and
Primer3 source deliveries do not contain their corresponding sources.

## Source access

The third-party recipient materials provide the unmodified official certifi
2026.7.22 source archive under MPL 2.0, including its certificate bundle.
Its original public source is also available at
<https://pypi.org/project/certifi/2026.7.22/#files>.
The recorded checksum is
`741e2c3b351ddf169a738da9f2c048608ff7f2c5cc02f1ebc6b118bb090d5d55`.
The Qt/PySide and independent Primer3 engine source kits have their own manifests,
build instructions and delivery conditions. None of these materials permits
removing another component's copyright or changing SproutGene's own license
without the necessary rights.
