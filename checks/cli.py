"""Recorded CLI cases covering a rounded tree and a small positive variance."""
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent))
from betamntd_exact import main


def transcript():
    output = StringIO()
    with TemporaryDirectory() as directory, redirect_stdout(output):
        root = Path(directory)
        args = [str(root / name) for name in ('tree.nwk', 'a.txt', 'b.txt')]
        for name in ('a', 'b'):
            (root / (name + '.txt')).write_text(name + '\n')
        for tree in ('((a:1,b:1):1,c:2.00000001);',
                     '((a:0.999999,b:0.999999):0.000001,c:1);',
                     '((a:1,b:1):1,(c:1,d:1):1,(e:1,f:1):1);',
                     '((a:1,b:1):1,(c:1.000000000000000001,d:1.000000000000000001):0.999999999999999999,(e:1,f:1):1);'):
            print(tree)
            (root / 'tree.nwk').write_text(tree)
            if main(args):
                raise RuntimeError('command failed')
    return output.getvalue()


if __name__ == '__main__':
    text = transcript()
    if '--write' in sys.argv:
        (here / 'cli.txt').write_text(text, encoding='utf-8')
    if text != (here / 'cli.txt').read_text(encoding='utf-8'):
        raise SystemExit('CLI output differs from checks/cli.txt\n' + text)
    print('rounded limits and withheld score match checks/cli.txt')
