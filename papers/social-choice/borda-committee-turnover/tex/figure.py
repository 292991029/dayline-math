"""Regenerate the language-neutral vector figures with ReportLab."""
from pathlib import Path
import sys
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
import reportlab

# Embed the three text faces so that a PDF viewer need not substitute fonts.
font_dir = Path(reportlab.__file__).resolve().parent/'fonts'
for name in ('Vera', 'VeraBd', 'VeraIt'):
    pdfmetrics.registerFont(TTFont(name, str(font_dir/(name+'.ttf'))))

base = Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'code'))
from frontier import feasible, voters, candidates
from sharp import minimum

pdf = Canvas(str(base/'sizes.pdf'),pagesize=(470,148),invariant=1,initialFontName='Vera')
pdf.setAuthor("")
pdf.setTitle('Exact feasible sizes in two Borda elections')
ink,teal,grey,dim,red = map(HexColor,['#17364D','#027968','#B7C6CC','#526776','#BC4E2A'])

def label(x,y,s,size=8,color=ink,font='Vera',align=0):
    pdf.setFillColor(color)
    pdf.setFont(font,size)
    [pdf.drawString,pdf.drawCentredString,pdf.drawRightString][align](x,y,str(s))

def panel(x0,k,h,n_min,n_max,d_min,d_max,step):
    offset = x0+21
    y0 = 24
    span = (n_max-n_min)*step
    label(x0+3,135,'k = %s,   h = %s'%(k,h),10,ink,'VeraBd')
    pdf.setStrokeColor(grey)
    pdf.setLineWidth(0.45)
    pdf.line(x0+2,128.5,offset+span+7,128.5)
    label(x0+7,115,'d',9,ink,'VeraIt',1)
    delta = 83/(d_max-d_min)
    for d in range(d_min,d_max+1):
        y = y0+delta*(d-d_min)
        label(x0+7,y-2.6,d,8,dim,'Vera',1)
        for n in range(n_min,n_max+1):
            x = offset+(n-n_min)*step
            if feasible(k,h,n,d):
                pdf.setFillColor(teal if d==voters(k,h,n) else ink)
                pdf.circle(x,y,3.3 if d==voters(k,h,n) else 2.35,stroke=0,fill=1)
            elif d>voters(k,h,n):
                pdf.setStrokeColor(red)
                pdf.setLineWidth(1.3)
                pdf.line(x-2.3,y-2.3,x+2.3,y+2.3)
                pdf.line(x-2.3,y+2.3,x+2.3,y-2.3)
            else:
                pdf.setFillColor(grey)
                pdf.circle(x,y,1.0,stroke=0,fill=1)
    for n in range(n_min,n_max+1):
        if k==10 or n in (29,30,33,38,43,49,52):
            label(offset+(n-n_min)*step,8,n,8,dim,'Vera',1)
    label(offset+span+11,8,'n',9,ink,'VeraIt')

panel(0,14,6,29,52,7,12,12.3)
panel(342,10,9,21,25,5,10,20)
pdf.showPage()
pdf.save()

# The first curve is minimized at the smallest possible electorate for each k.
# The second keeps d fixed. Hollow markers show where both curves coincide.
pdf = Canvas(str(base/'seats.pdf'),pagesize=(470,166),invariant=1,initialFontName='Vera')
pdf.setAuthor("")
pdf.setTitle('Minimum field size as k varies, h = 10')
def xpos(k):
    return 37+(k-81)*14

def ypos(n):
    return 20+n*0.047

def line(x,y,u,v,color,width=0.6):
    pdf.setStrokeColor(color)
    pdf.setLineWidth(width)
    pdf.line(x,y,u,v)

label(3,151,'h = 10',10,ink,'VeraBd')
label(37,143,'n',9,ink,'VeraIt',1)
for t in range(0,2501,500):
    y = ypos(t)
    label(26,y-2.5,t,7.5,dim,align=2)
    line(32,y,453,y,'#CED9DF',0.55)
for k in [81,85,90,95,100,105,110]:
    label(xpos(k),7,k,8,dim,align=1)
label(457,7,'k',9,ink,'VeraIt')
for k in [90.5,100.5]:
    pdf.setDash([2,2])
    line(xpos(k),20,xpos(k),141,grey,0.65)
    pdf.setDash([])
for j,col in enumerate((red,teal)):
    x = 235+j*123
    line(x,155,x+21,155,col,1)
    pdf.setStrokeColor(col)
    pdf.setFillColor(col if j else '#FFFFFF')
    pdf.circle(x+10,155,2.0 if j else 3.1,stroke=1,fill=1)
    label(x+28,152,'d = 2 ceil(k / h) + 1' if j else 'd = 23',8,ink)
    before = None
    for k in range(81,111):
        d,n0 = minimum(k,10)
        n = n0 if j else candidates(k,10,23)
        x,y = xpos(k),ypos(n)
        if before:
            if j and k in (91,101):
                pdf.setDash([2,2])
            line(*before,x,y,col,1.1 if j else 1.35)
            pdf.setDash([])
        before = (x,y)
    for k in range(81,111):
        n = minimum(k,10)[1] if j else candidates(k,10,23)
        pdf.setStrokeColor(col)
        pdf.setLineWidth(1.15)
        pdf.setFillColor(col if j else '#FFFFFF')
        pdf.circle(xpos(k),ypos(n),1.75 if j else 3.1,stroke=1,fill=1)
label(xpos(100)-5,ypos(2111)+7,'2111',8,teal,'VeraBd',1)
label(xpos(100)-2,ypos(771)-21,'771',8,red,'VeraBd',2)
label(xpos(101)+9,ypos(840)-13,'840',8,ink,'VeraBd')
pdf.showPage()
pdf.save()

# All attainable numbers of changes at each committee size. Both axes are discrete.
from overlap import maximum
pdf = Canvas(str(base/'overlap.pdf'),pagesize=(470,166),invariant=1,initialFontName='Vera')
pdf.setAuthor("")
pdf.setTitle('Possible numbers of replacements by committee size')
label(3,151,'n = 41,   h = 1,   d = 41',10,ink,'VeraBd')
label(12,138,'k',9,ink,'VeraIt',1)
label(457,6,'K',9,ink,'VeraIt')
def column(K):
    return 25+11*(K-1)
for k in [0,5,10,13]:
    y = 21+8.65*k
    label(13,y-2.6,k,8,dim,align=2)
    line(19,y,column(39)+6,y,'#D9E2E7',0.5)
for K in range(1,40):
    cap = maximum(K,1,41,41)
    assert cap==min(K,40-K,13)
    for k in range(cap+1):
        pdf.setFillColor(teal if k==cap else '#879EAD')
        pdf.circle(column(K),21+8.65*k,2.6 if k==cap else 1.5,stroke=0,fill=1)
    if K in [1,5,10,13,15,20,25,27,30,35,39]:
        label(column(K),6,K,8,dim,align=1)
for K in (13,27):
    line(column(K),140,column(K),146,teal,0.8)
    label(column(K),150,str(K),8,teal,'VeraBd',1)
label(column(20),150,'M = 13',9,teal,'VeraBd',1)
pdf.showPage()
pdf.save()
