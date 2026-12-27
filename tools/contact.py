"""contact sheet of PDF pages for visual checks: contact.py in.pdf out.png first last cols dpi"""
import sys, pypdfium2 as P; from PIL import Image
f, o, a, b, c, d = sys.argv[1], sys.argv[2], *map(int, sys.argv[3:7]); D = P.PdfDocument(f); I = [D[i].render(scale=d / 72).to_pil() for i in range(a - 1, min(b, len(D)))]; w = max(i.width for i in I); h = max(i.height for i in I); r = -(-len(I) // c); M = Image.new('RGB', (w * c, h * r), 'white')
for k, i in enumerate(I): M.paste(i, (w * (k % c), h * (k // c)))
M.save(o); print(M.size, len(D))
