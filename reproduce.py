"""Recreate the sample circuits, diagram data and evidence accompanying the article."""
from pathlib import Path
import subprocess
import sys


def main():
    if sys.version_info < (3,10):
        raise SystemExit("Use Python 3.10 or later")
    if not __debug__:
        raise SystemExit("Checks require assertions. Remove -O and unset PYTHONOPTIMIZE.")
    root = Path(__file__).resolve().parent
    examples = root / 'examples'
    examples.mkdir(exist_ok=True)
    (root / 'figures').mkdir(exist_ok=True)
    records = []
    for script, args, output in (
        ('excitation', ['2'], examples / 'double.qasm'),
        ('excitation', ['3'], examples / 'triple.qasm'),
        ('resources', ['--plots'], None), ('check_geometry', [], None), ('tradeoff', [], None),
        ('budget_plot', [], None), ('check_endpoints', [], None),
        ('check_thresholds', [], None),
        ('check_packed', [], None),
        ('verify', list('12345'), None),
        ('hierarchy', [], None), ('sampled', [], None), ('selective', [], None),
        ('variational_update', [], None)
    ):
        script_path = 'code/' + script + '.py'
        caption = ' '.join(['python3', script_path] + args)
        print(caption, flush=True)
        result = subprocess.run([sys.executable, '-B', script_path, *args], cwd=root,
                                text=True, stdout=subprocess.PIPE, check=True)
        if output is not None:
            output.write_text(result.stdout, encoding='utf-8')
        else:
            records.extend([caption + '\n', result.stdout, '\n'])
            print(result.stdout.strip())
    (root/'checks.txt').write_text(''.join(records), encoding='utf-8')


if __name__ == '__main__':
    main()
