from PIL import Image,ImageDraw,ImageFont
from pathlib import Path
out=Path('structure_figures')
red='#B83610';gold='#845000';pink='#A01280';navy='#17374A'
labels={
'HB0':[('Y276A',201,105,242,48,red),('M228A',183,141,122,55,red),('Q311A',37,151,45,212,pink),('Q431A',187,190,120,216,pink),('Q403A',221,224,283,277,pink)],
'HB1':[('M228',140,120,66,84,red),('Y276',184,282,69,300,red),('L85',240,115,326,97,gold),('R81',207,210,326,190,gold),('E80',250,255,330,291,gold)],
'Full0':[('F366 – L374',256,193,288,69,red)],
'Full1':[('F366',125,118,61,63,red),('T370',147,192,58,183,red),('L374',169,282,64,311,red),('A55',245,150,322,109,gold),('Y89',225,176,327,166,gold),('W74',260,245,336,281,gold)]}
S=3
def xy(x,y):return (int(x*S),int(y*S))
for name,ls in labels.items():
 pic=Image.open(out/(name+'.png')).convert('RGB').resize(xy(400,400))
 draw=ImageDraw.Draw(pic)
 for txt,x,y,a,b,col in ls:
  f=ImageFont.truetype('C:/Windows/Fonts/arialbd.ttf',16*S)
  w=draw.textlength(txt,font=f)/S/2+6
  if name=='Full0':draw.ellipse([xy(x-23,y-23),xy(x+23,y+23)],outline=red,width=6);y-=23
  for color,th in [('white',8),(navy,4)]:draw.line([xy(x,y),xy(a,b)],fill=color,width=th)
  draw.ellipse([xy(x-3,y-3),xy(x+3,y+3)],fill=navy,outline='white',width=2)
  draw.rounded_rectangle([xy(a-w,b-12),xy(a+w,b+12)],radius=9,fill='white',outline=col,width=3)
  draw.text(xy(a,b),txt,anchor='mm',font=f,fill=col)
 pic.save(out/(name+'labels.png'))
for k in ['HB','Full']:
 merged=Image.new('RGB',xy(816,400),'white')
 for j in [0,1]:merged.paste(Image.open(out/(k+str(j)+'labels.png')),xy(416*j,0))
 ImageDraw.Draw(merged).line([xy(408,14),xy(408,386)],fill='#CAD8DB',width=3)
 merged.save(out/(k+'_interface.png'))
