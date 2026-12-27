"""Regenerate portable figures in manuscript order from the numerical archive."""
from pathlib import Path
import tempfile,subprocess,argparse,sys,shutil,json
base=Path(__file__).resolve().parent
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--piv',type=Path,help='Original MODULO ZIP archive')
parser.add_argument('--tex',action='store_true')
parser.add_argument('--out',type=Path,default=Path('figures'))
parser.add_argument('--rebuild-pressure',action='store_true',help='Rebuild and verify Figure 10 with pdfLaTeX and Poppler')
args=parser.parse_args()
sequence=json.loads((base/'order.json').read_text())
assert sequence[9]=='plate' and sorted(sequence[:9]+sequence[10:])==list(range(1,14))
args.out.mkdir(parents=True,exist_ok=True)
with tempfile.TemporaryDirectory() as tmp:
    for script in ('plot.py','extra.py'):
        cmd=[sys.executable,'-B',str(base/script),'--out',tmp]
        if args.tex:cmd+=['--tex']
        if script=='plot.py'and args.piv:cmd+=['--piv',str(args.piv)]
        subprocess.run(cmd,check=True,stdout=subprocess.DEVNULL)
    for target,source in enumerate(sequence,1):
        if source==6 and not args.piv:
            print('Skipped Figure',target,'which requires the original PIV archive.')
            continue
        out=args.out/f'Figure{target:02d}.pdf'
        if source=='plate':
            folder=base.parent/'work/experiments/rev7/plate'
            if args.rebuild_pressure:
                folder=Path(shutil.copytree(folder,Path(tmp)/'plate'))
                for script in ('draw.py','verify.py'):
                    subprocess.run([sys.executable,'-B',script],cwd=folder,check=True)
            shutil.copyfile(folder/'Figure10.pdf',out)
        else:
            shutil.copyfile(Path(tmp)/f'Figure{source:02d}.pdf',out)
        print(out)
