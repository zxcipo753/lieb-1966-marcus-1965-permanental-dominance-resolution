from contextlib import redirect_stdout
from pathlib import Path
from subprocess import Popen, run, PIPE
from tempfile import TemporaryDirectory
import os
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT))
from verify_prices import emit, require


def verify():
    expected = {(top,bottom) for top in range(2,34) for bottom in range(top+1)}
    require(len(expected)==592)
    with TemporaryDirectory() as folder:
        executable = Path(folder)/'compact'
        tables = Path(folder)/'tables'
        flags = [os.environ.get('CXX','c++'),'-O3','-std=c++17','-pthread','-ffp-contract=off',
                 '-fno-fast-math','-Wall','-Wextra','-Werror']
        regression = Path(folder)/'test_division'
        run([*flags,ROOT/'test_division.cpp','-o',regression],check=True)
        run([regression],check=True)
        run([*flags,ROOT/'compact.cpp','-o',executable],check=True)
        with tables.open('w') as stream,redirect_stdout(stream):
            emit(True)
        print('PASS integer tables: 35 knots, 20 shape bins, 321 polygon nodes',flush=True)
        threads = int(os.environ.get('THREADS',min(14,os.cpu_count() or 1)))
        require(1<=threads<=32)
        command = [str(executable),str(tables),'batch',str(threads),'0','250000000','8191']
        total = leaves = depth = 0
        with Popen(command,stdout=PIPE,text=True) as process:
            try:
                for line in process.stdout:
                    top,bottom,size,height,stopped,count,hidden,passed,attempt,linear,duplicated,*splits = map(int,line.split())
                    require((top,bottom) in expected and stopped==0 and 0<=height<=145)
                    require(len(splits)==7 and min(splits)>=0 and size==2*count-1 and sum(splits)==count-1)
                    require(attempt>=linear>=0 and min(hidden,passed)>=0)
                    require(count-1<=duplicated<=400*(count-1))
                    require(hidden+passed+linear==400+duplicated)
                    expected.remove((top,bottom))
                    total += size
                    leaves += count
                    depth = max(depth,height)
                    if os.environ.get('DETAIL'):
                        print(line.strip(),flush=True)
                    elif not len(expected)%50:
                        print(592-len(expected),'of 592 motion pairs,',total,'nodes',flush=True)
            except BaseException:
                process.terminate()
                raise
            require(process.wait()==0)
        require(not expected and total+592==2*leaves)
        print('PASS compact comparison:',total,'nodes,',leaves,'leaves, depth',depth,flush=True)


if __name__=='__main__':
    verify()
