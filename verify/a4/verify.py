from pathlib import Path
from subprocess import run
import sys


def main():
    root = Path(__file__).resolve().parent
    for name in ('upper','cut','deletion','projection','field','tail','compact'):
        script = root/f'verify_{name}.py'
        print('Checking',script.name,flush=True)
        run([sys.executable,'-O','-I','-W','error','-B',str(script)],check=True)
    print('PASS quartic modulus comparison: analytic certificate inputs and complete compact cover')


if __name__=='__main__':
    main()
