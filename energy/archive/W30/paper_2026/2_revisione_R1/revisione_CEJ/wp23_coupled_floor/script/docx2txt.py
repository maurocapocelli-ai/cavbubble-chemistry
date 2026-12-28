import sys, zipfile, re
from xml.etree import ElementTree as ET
W='{http://schemas.openxmlformats.org/wordprocessingml/2006/main}'
def text(path):
    z=zipfile.ZipFile(path)
    root=ET.fromstring(z.read('word/document.xml'))
    body=root.find(W+'body')
    out=[]
    def para(p):
        s=''
        for t in p.iter():
            if t.tag==W+'t': s+=t.text or ''
            elif t.tag==W+'tab': s+='\t'
        return s
    for el in body:
        if el.tag==W+'p':
            out.append(para(el))
        elif el.tag==W+'tbl':
            for tr in el.iter(W+'tr'):
                cells=[]
                for tc in tr.findall(W+'tc'):
                    cells.append(' '.join(para(p) for p in tc.iter(W+'p')))
                out.append(' | '.join(cells))
            out.append('')
    return '\n'.join(out)
open(sys.argv[2],'w',encoding='utf-8').write(text(sys.argv[1]))
