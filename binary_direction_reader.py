"""Export the small binary-map coordinates displayed in the Corner direction reader."""
import argparse
import json
from pathlib import Path


def catalogue(results):
    controls = json.loads((results/'binary-direction-gap.json').read_text())
    orders = list(controls['censuses'])
    orders.append(json.loads((results/'binary-direction-gap-64.json').read_text()))
    clubs = json.loads((results/'binary-three-clubs.json').read_text())['small']
    return dict(
        gap=[dict(order=r['q'], modulus=r['modulus'],
                  examples=[dict(label=f'{k} missing', images=r['examples'][k], maps=r['counts'][k])
                            for k in sorted(r['counts'],key=int)]) for r in orders],
        clubs=[dict(order=r['q'], modulus=r['fieldPolynomial'],
                    examples=[dict(label=f'Subspace {i}',images=c['images'],stabilizer=c['stabilizer'])
                              for i,c in enumerate(r['classes'],1)]) for r in clubs])


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('output',type=Path)
    args = cli.parse_args()
    args.output.write_text(json.dumps(catalogue(Path('results')),separators=(',',':'))+'\n',encoding='utf-8')
