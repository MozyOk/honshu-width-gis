import csv
a=list(csv.DictReader(open('years.csv')))
svg=['<svg xmlns="http://www.w3.org/2000/svg" width="880" height="366" viewBox="0 0 880 366" fill="#183e44" font-family="sans-serif" font-size="16"><rect width="880" height="366" fill="#faf9f4"/>']
def text(x,y,s):svg.append(f'<text x="{x}" y="{y}">{s}</text>')
text(24,32,'長浜でまとめられる年間の荷物（万トン）   /   仮定に基づく比較')
for i in range(7):
 y=294-37*i
 text(25,y+5,i);svg.append(f'<path d="M54 {y}h798" stroke="#ddd"/>')
for i in [0,5,15,25,35,45,51]:text(35+15.5*i,322,1975+i)
for key,c,label,x in [('pooled_offer_t','#007967','共同集荷',55),('separate_offer_t','#ac5028','個別手配',255),('', '#4a4f68','必要量 3.6 万t',478)]:
 pts=' '.join(f"{55+i*15.5},{294-37*(float(r[key])/10000 if key else 3.6):.1f}" for i,r in enumerate(a))
 dash='' if key else 'stroke-dasharray="6 4"'
 svg.append(f'<polyline points="{pts}" fill="none" stroke="{c}" stroke-width="3" {dash}/><path d="M{x} 345h32" stroke="{c}" stroke-width="4" {dash}/>')
 text(x+42,351,label)
open('demand.svg','w').write(''.join(svg)+'</svg>')
