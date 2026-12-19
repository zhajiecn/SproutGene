# GNU scientific runtime libraries

> Windows 0.3.0 请先查阅许可目录根部的 WINDOWS.md。下文的历史构建名称、macOS 路径和工具链仅用于对应平台或历史版本。

These separately distributed libraries are part of the official SciPy 1.17.1
CPython 3.11, macOS 14+, arm64 wheel. SciPy's own BSD license is distinct from
the libraries' licenses. The macOS application rewrites their load paths and
applies ad-hoc signatures; it does not claim to have authored their implementation.

| Library | Original license | Required scope |
| --- | --- | --- |
| libgfortran.5.dylib | GPL-3.0-or-later with GCC Runtime Library Exception 3.1 | Retain original notices and supply corresponding source for the distributed library using an applicable GPLv3 method. Confirm the exception's conditions for independent compiled modules. |
| libgcc_s.1.1.dylib | GPL-3.0-or-later with GCC Runtime Library Exception 3.1 | Same separate library-distribution and exception review. |
| libquadmath.0.dylib | LGPL-2.1-or-later | Retain notices, library source and applicable combined-work/replacement rights; do not apply the GCC exception by assumption. |

Full original text is in
`GeneralPackages/scipy-1.17.1/scipy-1.17.1.dist-info/LICENSE.txt`.
Official explanation: <https://www.gnu.org/licenses/gcc-exception-3.1-faq.en.html>.
Exception: <https://www.gnu.org/licenses/gcc-exception-3.1.en.html>.
LGPL: <https://www.gnu.org/licenses/old-licenses/lgpl-2.1.html>.

The actual SciPy wheel records GCC/gfortran 13.4.0. Source correspondence has
now been recovered more specifically: the three libraries in the officially
checksummed Homebrew gcc@13 13.4.0 arm64_sonoma bottle have identical UUIDs and
all arm64 file-backed sections to the SciPy originals and application copies.
The bottle's embedded recipe exactly matches fixed Homebrew commit
`cd5d1cfa7c8f16545c3c14e3d7607c960c890be1` after removal of its bottle block;
that same commit lists the exact bottle checksum. This identifies the complete
GCC source release and fixed Darwin patch, rather than guessing from a compiler
version or using current Homebrew master.

The separate recipient folder
`SproutGene-GNURuntimeSource-13.4.0-arm64-sonoma/` is being assembled with the
complete official source archive, fixed recipe/patch, original licenses,
build/replacement instructions and manifests. Its integrity and an actual
compatible replacement in an independently signed application copy must be
validated before representing the source/replacement gate as closed. This
package notice intentionally does not itself assert that those pending tests
have passed; use the accompanying final recipient manifest and acceptance
record. Qt and Primer3 source kits do not supply these GNU libraries' sources.

Users' rights under these licenses take precedence over inconsistent terms
purporting to restrict replacement, modification or permitted reverse
engineering. The distribution-channel and EULA review is separate from this
technical component inventory.
