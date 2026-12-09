#!/usr/bin/env python3
"""Render a pltfile to a trimmed PNG: tplt -> SVG -> rsvg-convert -> trim.

    python3 render.py fig1 [width]

PLT draws on a fixed page, so a figure that is not page-shaped leaves a wide
white margin. rsvg-convert cannot crop, so the white border is trimmed here.
"""
import subprocess, sys
from PIL import Image, ImageChops

def render(base, width=1400, margin=14):
    svg, png = base + '.svg', base + '.png'
    with open(svg, 'wb') as f, open(base + '.err', 'wb') as e:
        r = subprocess.run(['tplt', '-m8', base + '.plt'], stdout=f, stderr=e)
    if r.returncode:
        sys.exit('tplt failed on %s.plt, see %s.err' % (base, base))
    subprocess.run(['rsvg-convert', '-w', str(width), svg, '-o', png], check=True)
    im = Image.open(png).convert('RGB')
    bbox = ImageChops.difference(im, Image.new('RGB', im.size, (255, 255, 255))).getbbox()
    if bbox:
        l, t, r2, b = bbox
        im = im.crop((max(0, l - margin), max(0, t - margin),
                      min(im.width, r2 + margin), min(im.height, b + margin)))
        im.save(png)
    print('%s  %dx%d' % (png, im.width, im.height))

if __name__ == '__main__':
    render(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 1400)
