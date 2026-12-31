"""Place the unchanged MATLAB raster panels on labelled 300 dpi canvases."""
from pathlib import Path
from PIL import Image, ImageDraw, ImageFont, ImageChops
from matplotlib import font_manager
import sys, re
root=Path(sys.argv[1])
for folder in ['panels/PNG','figure_uploads','figure_previews']:
    (root/folder).mkdir(exist_ok=True,parents=True)
font=ImageFont.truetype(font_manager.findfont('Times New Roman'),44)
for n,count in [(4,2),(5,6),(6,4),(7,6),(8,4)]:
    canvas=Image.new('RGB',(2232,837*(count//2)),'white')
    pen=ImageDraw.Draw(canvas)
    for j,letter in enumerate('ABCDEF'[:count]):
        name=f'Fig{n}{letter}'
        path=root/f'panels/TIFF/{name}.tif'
        with Image.open(path) as raw:
            assert raw.size==(1116,795)
            im=raw.convert('RGB')
        x0,y0,x1,y1=ImageChops.invert(im).getbbox()
        assert min(x0,y0,1116-x1,795-y1)>2
        im.save(path,compression='tiff_lzw',dpi=(300,300))
        im.save(root/f'panels/PNG/{name}.png',dpi=(300,300))
        eps=root/f'panels/EPS/{name}.eps'
        eps.write_bytes(re.sub(rb'(?m)^%%Title: [^\r\n]*',b'%%Title: '+eps.name.encode(),eps.read_bytes()))
        x,y=j%2*1116,j//2*837
        canvas.paste(im,(x,y+42))
        pen.text((x+16,y),letter,font=font,fill='black')
    canvas.save(root/f'figure_previews/Fig{n}.png',dpi=(300,300))
    canvas.save(root/f'figure_uploads/Fig{n}.tif',compression='tiff_lzw',dpi=(300,300))


