"""Build the project's own bounded affine kernel; no run-time downloads."""
from pathlib import Path
import os
import re
import shutil
import subprocess
import sys
import tempfile


def build_kernel(destination=None, *, deployment_target="14.0"):
    root=Path(__file__).resolve().parents[1]
    destination=Path(destination or root/'sproutgene/core/native')
    destination.mkdir(parents=True,exist_ok=True)
    suffix='.dylib' if sys.platform=='darwin' else '.dll' if sys.platform=='win32' else '.so'
    output=destination/('sanger_scores'+suffix)
    source=root/'sproutgene/core/native/sanger_scores.c'
    with tempfile.TemporaryDirectory(prefix='score-build-',dir=destination) as folder:
        work=Path(folder);temporary=work/output.name
        if sys.platform=='win32':
            command=f'cl /nologo /O2 /fp:strict /LD "{source}" /Fo"{work / "scores.obj"}" /link /OUT:"{temporary}"'
            if not shutil.which('cl'):
                finder=Path(os.environ.get('ProgramFiles(x86)','C:/Program Files (x86)'))/'Microsoft Visual Studio/Installer/vswhere.exe'
                installed=subprocess.check_output([str(finder),'-latest','-products','*','-requires','Microsoft.VisualStudio.Component.VC.Tools.x86.x64','-property','installationPath'],text=True).strip()
                if not installed:raise RuntimeError('Sanger kernel requires Visual Studio C++ Build Tools')
                setup=Path(installed)/'VC/Auxiliary/Build/vcvars64.bat'
                command=f'call "{setup}" >nul && {command}'
            subprocess.run(command,shell=True,cwd=work,check=True)
        else:
            compiler=shutil.which('clang') or shutil.which('cc')
            if not compiler:raise RuntimeError('Sanger kernel requires a local C compiler')
            command=[compiler,'-O3','-ffp-contract=off','-fno-fast-math',
                     '-dynamiclib' if sys.platform=='darwin' else '-shared','-fPIC']
            if sys.platform=='darwin':
                if not re.fullmatch(r'\d+\.\d+(?:\.\d+)?',deployment_target):
                    raise ValueError('Invalid macOS deployment target')
                # Current scientific dependencies require 14; do not inherit host SDK 26.
                command.append('-mmacosx-version-min='+deployment_target)
            command.extend([str(source),'-o',str(temporary)])
            subprocess.run(command,check=True)
        os.replace(temporary,output)
    return output


if __name__=='__main__':print(build_kernel())
