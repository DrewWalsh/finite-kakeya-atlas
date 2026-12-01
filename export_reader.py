"""Export the reader's data and draw its order-eleven plate from verified witnesses."""
from pathlib import Path
import argparse
import json
from constructions import Field
from verify import verify

ROOT = Path(__file__).resolve().parent


def atlas(out):
    read = lambda p: json.loads(p.read_text(encoding='utf-8-sig'))
    planes = []
    for path in (ROOT / 'results').glob('order-*.json'):
        q, total, _ = verify(path)
        plane = read(path)
        plane['total'] = str(total)
        for row in plane['results']:
            row['presentations'] = str(row['presentations'])
        planes.append(plane)
    from verify_larger import verify as verify_larger
    for q in (16,17,19):
        verify_larger(q)
        planes.append(read(ROOT / 'results' / f'existence-{q}.json'))
    contents = dict(planes=sorted(planes, key=lambda plane: plane['order']),
                    starred=read(ROOT / 'results/starred.json'),
                    classes=read(ROOT / 'results/switch-orbits.json')+read(ROOT / 'results/larger-orbits.json'))
    (out / 'finite-plane-census.json').write_text(
        json.dumps(contents, separators=(',', ':')) + '\n', encoding='utf-8', newline='\n')


def five_rays(out):
    from five_witnesses import vectors, intercepts
    records = []
    for q, p in ((37,37),(41,41),(49,7),(64,2),(81,3),(125,5),(128,2),(243,3)):
        f = Field(q)
        examples = []
        for d, vs in sorted(vectors(f,p).items()):
            bs, losses = intercepts(f,vs)
            size = q*q-5*q+25-d
            assert len(f.union(bs)) == size
            rays = []
            for i,(x,y) in enumerate(vs):
                arrivals = []
                for j,(a,b) in enumerate(vs):
                    if j != i:
                        det = f.add[f.mul[x][b]][f.neg[f.mul[y][a]]]
                        arrivals.append(dict(line=j,at=f.inv[det]))
                assert len(arrivals)-len({r['at'] for r in arrivals})==losses[i]
                rays.append(arrivals)
            examples.append(dict(loss=d,size=size,rays=rays,intercepts=bs))
        records.append(dict(order=q,characteristic=p,examples=examples))
    (out / 'five-ray-witnesses.json').write_text(
        json.dumps(records,separators=(',',':'))+'\n',encoding='utf-8',newline='\n')


def plate(out):
    from PIL import Image, ImageDraw, ImageFont
    field = Field(11)
    source = json.loads((ROOT / 'results/order-11.json').read_text(encoding='utf-8-sig'))
    rows = {r['size']: r for r in source['results']}
    canvas = Image.new('RGB', (1260, 690), '#f4f0df')
    draw = ImageDraw.Draw(canvas)
    ink = '#233f3a'
    def font(size, serif=False):
        candidates = ['georgia.ttf', 'DejaVuSerif.ttf'] if serif else ['segoeui.ttf', 'DejaVuSans.ttf']
        for name in candidates:
            try:
                return ImageFont.truetype(name, size)
            except OSError:
                pass
        return ImageFont.load_default(size=size)
    draw.text((61, 42), 'A line in every direction', font=font(48, True), fill=ink)
    draw.text((63, 115), 'Twelve lines in the plane of order eleven', font=font(24), fill=ink)
    draw.line((63, 164, 1197, 164), fill='#758780', width=2)
    paper = '#e0decd'
    colors = [paper, '#96bab0', '#3a847d', '#205953', '#ae5235']
    for x0, size in ((76, 93), (831, 95)):
        bs = rows[size]['intercepts']
        for x in range(11):
            for y in range(11):
                n = int(x == bs[0]) + sum((m*x+b)%11 == y for m,b in enumerate(bs[1:]))
                left, top = x0 + 32*x, 204 + 32*(10-y)
                draw.rounded_rectangle((left, top, left+27, top+27), radius=5,
                                       fill=colors[min(n, 4)])
        assert len(field.union(bs)) == size
        draw.text((x0+173, 594), str(size)+' points', font=font(39, True), fill=ink, anchor='mm')
    draw.text((629, 346), '94', font=font(92, True), fill='#8c4631', anchor='mm')
    draw.line((556, 419, 703, 419), fill='#aa705a', width=2)
    draw.text((629, 451), 'no line choice', font=font(23), fill=ink, anchor='mm')
    draw.text((629, 484), 'covers this many', font=font(23), fill=ink, anchor='mm')
    canvas.save(out / 'the-missing-count.webp', quality=92, method=6)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--plate', action='store_true', help='also render the plate with Pillow')
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    atlas(args.output)
    five_rays(args.output)
    if args.plate:
        plate(args.output)
