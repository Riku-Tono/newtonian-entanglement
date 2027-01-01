"""Compile and run the integer verifier without opening a console window.
Use a Visual Studio developer environment on Windows or pass MSVC/SDK paths.
"""
from pathlib import Path
import subprocess,sys,os
here=Path(__file__).resolve().parent
out=Path(sys.argv[1]).resolve()
def run(cmd,fp=None):
    p=subprocess.run([str(x) for x in cmd],cwd=out,
        creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0),
        stdout=fp,stderr=subprocess.STDOUT)
    p.check_returncode()
if os.name=='nt':
    compiler='cl'
    if len(sys.argv)>2:
        vc=Path(sys.argv[2])
        sdk=Path(sys.argv[3])
        ver=sys.argv[4]
        compiler=vc/'bin/Hostx64/x64/cl.exe'
        os.environ['INCLUDE']=os.pathsep.join(map(str,[vc/'include',*(sdk/'Include'/ver/i for i in ['ucrt','shared','um','winrt'])]))
        os.environ['LIB']=os.pathsep.join(map(str,[vc/'lib/x64',*(sdk/'Lib'/ver/i/'x64' for i in ['ucrt','um'])]))
    opt=['/arch:AVX2'] if 'avx2' in sys.argv[5:] else []
    run([compiler,'/nologo','/O2','/std:c++20','/EHsc','/D_CRT_SECURE_NO_WARNINGS',*opt,here/'integer.cpp','/Fe:integer.exe'])
    exe=out/'integer.exe'
else:
    opt=['-mavx2'] if 'avx2' in sys.argv[2:] else []
    run(['c++','-O3','-std=c++20',*opt,here/'integer.cpp','-o','integer'])
    exe=out/'integer'
with (out/'integer.log').open('wb') as fp: run([exe],fp)
print((out/'integer.log').read_text())
