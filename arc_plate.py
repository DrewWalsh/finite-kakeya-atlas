"""Draw the three intersection counts of the published order-32 example."""
from pathlib import Path
import argparse
from PIL import Image,ImageDraw,ImageFont
from constructions import Field
from even_witnesses import km_graph


def draw_plate(out):
    field=Field(32)
    values,slopes=km_graph(field)
    points={(x,y) for y,x in enumerate(values)}
    lines=[]
    for count in (0,2,4):
        choices=[]
        for x in range(32):
            line={(x,y) for y in range(32)}
            if len(points&line)==count:
                choices.append((line,'Vertical at '+str(x)))
        for m in range(1,32):
            if m in slopes:continue
            for b in range(32):
                line={(x,field.mul[m][x]^b) for x in range(32)}
                if len(points&line)==count:
                    choices.append((line,'Slope '+str(m)+', intercept '+str(b)))
                    break
        if count==4: chosen=choices[0]
        else: chosen=next(v for v in choices if v[1].startswith('Slope'))
        lines.append(chosen)
    image=Image.new('RGB',(1260,640),'#f5f1e4')
    d=ImageDraw.Draw(image)
    def font(size,serif=False):
        for name in (('georgia.ttf','DejaVuSerif.ttf') if serif else ('segoeui.ttf','DejaVuSans.ttf')):
            try:return ImageFont.truetype(name,size)
            except OSError:pass
        return ImageFont.load_default(size=size)
    d.text((54,36),'Four at a time',fill='#213f39',font=font(50,True))
    d.text((56,109),'Three of the 1,057 lines in the plane of order 32',fill='#28473d',font=font(23))
    d.line((55,155,1205,155),fill='#839386',width=2)
    for i,(line,label) in enumerate(lines):
        left=72+i*416
        def xy(x,y):return left+x*10,195+(31-y)*10
        for x in range(32):
            for y in range(32):
                a,b=xy(x,y)
                d.point((a,b),fill='#929d8d')
        for x,y in line:
            a,b=xy(x,y);d.rectangle((a-2,b-2,a+2,b+2),fill='#a95832')
        for x,y in points:
            a,b=xy(x,y);d.ellipse((a-3,b-3,a+3,b+3),fill='#164640')
        for x,y in points&line:
            a,b=xy(x,y);d.ellipse((a-7,b-7,a+7,b+7),outline='#8c401f',width=2)
        n=len(points&line)
        d.text((left+155,550),str(n)+' points',fill='#213f39',font=font(34,True),anchor='mm')
        d.text((left+155,593),label,fill='#354b42',font=font(20),anchor='mm')
    image.save(out,quality=92,method=6)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path)
    draw_plate(parser.parse_args().output)
