"""Generate the optional vector illustration for the XeLaTeX notes."""
from pathlib import Path
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor as H
c=canvas.Canvas(str(Path(__file__).with_name('cut-example.pdf')), pagesize=(460,135))
c.setTitle('Two reflection intervals in the A2 example')
c.setAuthor('')
c.setLineCap(1)
def line(a,b,col,w=.6):
    c.setStrokeColor(H(col)); c.setLineWidth(w); c.line(*a,*b)
def text(x,y,s,col='#304D61',bold=False):
    c.setFillColor(H(col)); c.setFont('Helvetica-Bold' if bold else 'Helvetica',9); c.drawCentredString(x,y,s)
pts=[(0,0),(1/15,-1),(1/4,7/4),(2/3,-2),(1,1)]
for shift,a,b,k,col,bg,t,u in [(0,1/15,1/5,-1,'#00776E','#D7F0E9','1/15','1/5'), (235,2/3,8/9,-2,'#AD4828','#FAE5DC','2/3','8/9')]:
    def X(t): return shift+20+195*t
    def P(t,h): return X(t),69+22*h
    c.setFillColor(H(bg)); c.rect(X(a),22,X(b)-X(a),93,stroke=0,fill=1)
    for h in range(-2,3):
        line(P(0,h),P(1,h),'#D0DEE0' if h else '#718D99')
        text(X(0)-9,66+22*h,str(h))
    line(P(0,-2.1),P(0,2.1),'#8EA4AC')
    for s,e in zip(pts,pts[1:]):line(P(*s),P(*e),'#163D54',1.65)
    c.setFillColor(H('#163D54'))
    for s in pts: c.circle(*P(*s),2,fill=1,stroke=0)
    for x,h,tag in [(a,k,t),(b,k+2,u)]:
        c.setDash(1.7,1.7)
        line(P(x,h),(X(x),17),col,.8); c.setDash()
        text(X(x),6,tag,col,True)
        c.setFillColor(H(col)); c.setStrokeColor(H('#FFFFFF')); c.setLineWidth(.9)
        c.circle(*P(x,h),3.7,stroke=1,fill=1)
    line(P(a,k),P(b,k+2),col,2.7)
    text(X(1),6,'1'); text(X(1/4),117.5,'7/4')
c.showPage(); c.save()
