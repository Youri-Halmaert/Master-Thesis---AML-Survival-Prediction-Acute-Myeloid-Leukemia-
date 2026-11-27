from pathlib import Path
import re, html, math, unicodedata
import pypdfium2 as pdfium
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib import colors
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.enums import TA_LEFT
from reportlab.lib.pagesizes import A4
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, PageBreak, Image, Table, TableStyle, KeepTogether

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'output' / 'pdf'
ASSETS = ROOT / 'tmp' / 'pdfs' / 'assets'
OUT.mkdir(parents=True, exist_ok=True)
ASSETS.mkdir(parents=True, exist_ok=True)
source = next(ROOT.glob('*.pdf'))
pdf = pdfium.PdfDocument(str(source))

for n, idx in enumerate([4, 6, 7, 9, 11, 13], 1):
    page = pdf[idx]
    w, h = page.get_size()
    text = page.get_textpage()
    match = text.search(f'Figure {n}.').get_next()
    bottom = h - text.get_charbox(match[0])[3] - 5 if match else h - 54
    bitmap = page.render(scale=3).to_pil()
    bitmap.crop(tuple(round(v*3) for v in (49, 92, w-40, bottom))).save(ASSETS / f'figure{n}.png')

# Keep the reference list in its original form, without retyping author names.
for n, idx in enumerate([15, 16, 17], 1):
    page = pdf[idx]
    w, h = page.get_size()
    top = 91
    if n == 1:
        text = page.get_textpage()
        match = text.search('REFERENCES').get_next()
        top = h - text.get_charbox(match[0])[3] - 5
    original = page.render(scale=3).to_pil()
    if n == 1:
        # References begin at the bottom of the left column and continue
        # from the top of the right column. Preserve both complete columns.
        from PIL import Image as PILImage
        split = 301
        canvas = PILImage.new('RGB', (round((w-90)*3), round((h-121)*3)), 'white')
        left = original.crop(tuple(round(v*3) for v in (49, top, split, h-30)))
        right = original.crop(tuple(round(v*3) for v in (split, 91, w-41, h-30)))
        canvas.paste(left,(0,0))
        canvas.paste(right,(round((split-49)*3),0))
        canvas.save(ASSETS/f'biblio{n}.png')
    else:
        original.crop(tuple(round(v*3) for v in (49, top, w-41, h-30))).save(ASSETS/f'biblio{n}.png')

font_dir = Path('C:/Windows/Fonts')
for name, file in [('Arial','arial.ttf'), ('Arial-Bold','arialbd.ttf'), ('Arial-Italic','ariali.ttf')]:
    pdfmetrics.registerFont(TTFont(name, str(font_dir/file)))
pdfmetrics.registerFontFamily('Arial', normal='Arial', bold='Arial-Bold', italic='Arial-Italic', boldItalic='Arial-Bold')

INK = colors.HexColor('#243746')
BLUE = colors.HexColor('#075D75')
styles = {
    'body': ParagraphStyle('Body', fontName='Arial', fontSize=10.5, leading=15.2, spaceAfter=8, textColor=INK, splitLongWords=True),
    'h1': ParagraphStyle('Title', fontName='Arial-Bold', fontSize=24, leading=29, spaceAfter=19, textColor=BLUE, keepWithNext=True),
    'h2': ParagraphStyle('H2', fontName='Arial-Bold', fontSize=17, leading=21, spaceBefore=19, spaceAfter=12, textColor=BLUE, keepWithNext=True),
    'h3': ParagraphStyle('H3', fontName='Arial-Bold', fontSize=12.8, leading=17, spaceBefore=15, spaceAfter=9, textColor=BLUE, keepWithNext=True),
    'h4': ParagraphStyle('H4', fontName='Arial-Bold', fontSize=10.7, leading=15, spaceBefore=12, spaceAfter=7, textColor=INK, keepWithNext=True),
    'cell': ParagraphStyle('Cell', fontName='Arial', fontSize=8.1, leading=10.7, textColor=INK, splitLongWords=True),
    'cellhead': ParagraphStyle('Cellhead', fontName='Arial-Bold', fontSize=8.1, leading=10.7, textColor=colors.white, splitLongWords=True),
}

md = (ROOT/'tmp/pdfs/traduction_fr.md').read_text(encoding='utf-8')
# Use an unambiguous notation supported by the document font.
md = md.replace('ε_d^m', 'ε(d,m)').replace('τ_d^m', 'τ(d,m)').replace('y_nd^m', 'y(n,d,m)')
unsupported = sorted({c for c in md if ord(c)>32 and ord(c) not in pdfmetrics.getFont('Arial').face.charToGlyph})
if unsupported:
    raise ValueError('Unsupported glyphs: '+repr(unsupported))

def esc(s):
    return html.escape(s).replace('\n',' ')

width = A4[0]-104
story = []
lines = md.splitlines()
i=0
while i < len(lines):
    line=lines[i].strip()
    if not line:
        i+=1
        continue
    if line.startswith('#'):
        m = re.match(r'^(#{1,4}) (.*)',line)
        level = len(m.group(1)); text=m.group(2)
        if level==2 and text in ['Figures et légendes', 'Informations supplémentaires et déclarations', 'STAR+METHODS - Méthodes détaillées', 'Bibliographie']:
            story.append(PageBreak())
        if level==3 and text.startswith('Figure '):
            story.append(PageBreak())
        story.append(Paragraph(esc(text), styles[f'h{level}']))
        i+=1
    elif line.startswith('!FIG'):
        n=int(re.search(r'\d+',line).group())
        im=Image(str(ASSETS/f'figure{n}.png'))
        ratio=min(width/im.imageWidth, 560/im.imageHeight)
        im.drawWidth=im.imageWidth*ratio
        im.drawHeight=im.imageHeight*ratio
        story.extend([im,Spacer(1,12)])
        i+=1
    elif line=='!BIBLIO!':
        for n in range(1,4):
            if n>1: story.append(PageBreak())
            im=Image(str(ASSETS/f'biblio{n}.png'))
            ratio=min(width/im.imageWidth, 690/im.imageHeight)
            im.drawWidth=im.imageWidth*ratio; im.drawHeight=im.imageHeight*ratio
            story.extend([im,Spacer(1,8)])
        i+=1
    elif line.startswith('|'):
        rows=[]
        while i<len(lines) and lines[i].strip().startswith('|'):
            raw=[x.strip() for x in lines[i].strip().strip('|').split('|')]
            if not all(re.fullmatch('[-: ]+',x) for x in raw):
                rows.append(raw)
            i+=1
        cols=len(rows[0])
        if cols==3:
            ratios=[.47,.23,.30]
            if 'Caractéristique' in rows[0][0]: ratios=[.52,.24,.24]
        else: ratios=[1/cols]*cols
        cells=[[Paragraph(esc(v),styles['cellhead' if j==0 else 'cell']) for v in r] for j,r in enumerate(rows)]
        table=Table(cells,colWidths=[width*r for r in ratios],repeatRows=1,hAlign='LEFT')
        table.setStyle(TableStyle([
            ('BACKGROUND',(0,0),(-1,0),BLUE),
            ('ROWBACKGROUNDS',(0,1),(-1,-1),[colors.HexColor('#F1F6F8'),colors.white]),
            ('VALIGN',(0,0),(-1,-1),'TOP'),
            ('LEFTPADDING',(0,0),(-1,-1),7),('RIGHTPADDING',(0,0),(-1,-1),7),
            ('TOPPADDING',(0,0),(-1,-1),6),('BOTTOMPADDING',(0,0),(-1,-1),6),
            ('LINEBELOW',(0,0),(-1,0),.5,BLUE),
        ]))
        story.extend([table,Spacer(1,12)])
    elif line.startswith('- '):
        story.append(Paragraph('• '+esc(line[2:]),styles['body']))
        i+=1
    else:
        p=[line]; i+=1
        while i<len(lines) and lines[i].strip() and not lines[i].startswith(('#','|','!','- ')):
            p.append(lines[i].strip()); i+=1
        story.append(Paragraph(esc(' '.join(p)),styles['body']))

def footer(c, doc):
    c.saveState()
    c.setStrokeColor(colors.HexColor('#D8E4E9'))
    c.line(52, A4[1]-35, A4[0]-52, A4[1]-35)
    c.setFont('Arial',8)
    c.setFillColor(colors.HexColor('#617B88'))
    c.drawString(52,A4[1]-27,'Jayavelu et al. • Cancer Cell (2022) • Traduction française')
    c.drawString(52,29,'Les sous-types protéogénomiques de la LAM')
    c.drawRightString(A4[0]-52,29,str(doc.page))
    c.restoreState()

target=OUT/'Article_LAM_traduction_francaise.pdf'
doc=SimpleDocTemplate(str(target),pagesize=A4,rightMargin=52,leftMargin=52,topMargin=55,bottomMargin=48,
                      title='Les sous-types protéogénomiques de la leucémie aiguë myéloïde - Traduction française',
                      author='Jayavelu et al. ; traduction française du document fourni',
                      subject='Traduction française de The proteogenomic subtypes of acute myeloid leukemia')
doc.build(story,onFirstPage=footer,onLaterPages=footer)
print(target)

# Render every page to a contact sheet for layout inspection, plus a few full pages.
result=pdfium.PdfDocument(str(target))
from PIL import Image as PILImage, ImageDraw
thumb_w=190; thumb_h=269
for start in range(0,len(result),16):
    count=min(16,len(result)-start)
    sheet=PILImage.new('RGB',(thumb_w*4,(thumb_h+22)*math.ceil(count/4)),'#D9E1E5')
    draw=ImageDraw.Draw(sheet)
    for k in range(count):
        page=result[start+k].render(scale=.32).to_pil().convert('RGB')
        page.thumbnail((thumb_w-4,thumb_h))
        x=(k%4)*thumb_w; y=(k//4)*(thumb_h+22)
        draw.text((x+5,y+3),str(start+k+1),fill='black')
        sheet.paste(page,(x+2,y+20))
    sheet.save(ROOT/f'tmp/pdfs/qa_{start//16+1}.png')
print('PAGES',len(result))
for idx in [0,5,len(result)-4]:
    result[idx].render(scale=1.5).to_pil().save(ROOT/f'tmp/pdfs/qa_page{idx+1}.png')

# Confirm all main sections and figures survived the PDF generation.
all_text='\n'.join(result[j].get_textpage().get_text_range() for j in range(len(result)))
for expected in ['Résumé','Introduction','Discussion','STAR+METHODS','Bibliographie', 'Classification des patients par apprentissage automatique']:
    assert expected in all_text, expected
for n in range(1,7):
    assert f'Figure {n}.' in all_text
assert '!FIG' not in all_text and '!BIBLIO' not in all_text
(ROOT/'tmp/pdfs/final_extracted.txt').write_text(all_text,encoding='utf-8')
print('CHECKS OK',target.stat().st_size)
