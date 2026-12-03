"""Paint the recorded incidences with FeynArts, then typeset the vector atlas.

Run 'prepare' then diagram_paths.wl with FeynArts 3.12, then 'render'.
Dotted directed lines are ghosts, dashed lines are scalars, wavy lines
are gauge fields. A red slash is a cut, blue is P', dashed blue is R.
"""
from ast import literal_eval
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import combinations,product
from pathlib import Path
import gzip,json,math,sys
import numpy as np
import networkx as nx
from reportlab.lib.pagesizes import A4
from reportlab.pdfgen.canvas import Canvas

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
PDF=ROOT/'article_rewrite'/'feynarts'/'marked_graphs'
PDF.mkdir(parents=True,exist_ok=True)
def read(p):return json.loads(p.read_text())
def data_file(name):return HERE/'data'/name
def style(f):
    if f in ('c','cb'):return 'c'
    if f.startswith('V'):return 'V'
    if f in ('S','SP','SbP','FP','FbP','phi'):return 'S'
    if f in ('L','LP','F'):return 'F'
    return 'P'
def short(f):return {'SbP':'phibar','S':'phi','L':'L','V':'V','LP':'psi','c':'c'}.get(f,f)
def polar(deg):
    t=math.radians(deg);return np.array((math.cos(t),math.sin(t)))
def ring(n):
    if n==1:return {0:np.array((10.,9.))}
    return {i:np.array((10.,10.))+5.1*polar(90+360*i/n) for i in range(n)}
def edge(i,j,field='P',mark=''):return (i,j,field,mark)
def shape(title,nodes,edges,labels,ext,detail='',family=''):
    return dict(title=title,nodes=nodes,edges=edges,labels=labels,ext=ext,detail=detail,family=family)
def externalize(nodes,edges,labels,ext,assign):
    by=defaultdict(list)
    for v,name,field in assign:by[v].append((name,field))
    for v,rows in by.items():
        radial=np.asarray(nodes[v])-np.array((10.,10.))
        ang=math.degrees(math.atan2(radial[1],radial[0])) if np.linalg.norm(radial)>.1 else 90
        for j,(name,f) in enumerate(rows):
            n=len(nodes)
            nodes[n]=np.array(nodes[v])+3.7*polar(ang+ (j-(len(rows)-1)/2)*46)
            labels[n]=name;ext.add(n);edges.append(edge(v,n,f))
def make_ring(title,labels,fields,assign,marks=None,detail='',family=''):
    n=len(labels);nodes=ring(n); E=[edge(i,(i+1)%n,f,(marks or {}).get(i,'')) for i,f in enumerate(fields)]
    labs=dict(enumerate(labels)); ext=set()
    externalize(nodes,E,labs,ext,assign)
    return shape(title,nodes,E,labs,ext,detail,family)
def compact_term(n):
    if n.startswith('3g_'):return '3g'
    if n.startswith('4g_'):return '4g'
    if n.startswith('gg_'):return 'Yg'
    if n.startswith('gh_'):return 'gh'
    if n.startswith('mix_'):return 'M'
    if n.startswith('D0_'):return 'D'
    return n
def physics_name(s):
    return (s.replace('Ef_lin','Ef1').replace('Ef_nl','Ef2').replace('f_lin','f1')
            .replace('f_nl','f2').replace('dc0','dc').replace('L2','Lb'))
@lru_cache(None)
def layout(edges,n,external):
    # Fix the output ordering by rotating the two external endpoints onto the x axis.
    g=nx.Graph();g.add_nodes_from(range(n));g.add_edges_from((i,j) for i,j in edges if i!=j)
    p=nx.kamada_kawai_layout(g)
    if len(external)>=2:
        vec=p[external[1]]-p[external[0]]
        t=math.atan2(vec[1],vec[0])
        rot=np.array([[math.cos(t),math.sin(t)],[-math.sin(t),math.cos(t)]])
        p={i:rot@v for i,v in p.items()}
    a=np.asarray(list(p.values()));center=(a.max(0)+a.min(0))/2
    scale=min(17/max(np.ptp(a[:,0]),.01),15/max(np.ptp(a[:,1]),.01))
    return {i:(p[i]-center)*scale+np.array([10.,10.]) for i in p}
def free_graph(title,labels,es,assign,detail='',family=''):
    labs=dict(enumerate(labels));edges=list(es);ext=[]
    for i,label,f in assign:
        j=len(labs);labs[j]=label;ext.append(j);edges.append(edge(i,j,f))
    pos=layout(tuple(sorted((min(i,j),max(i,j)) for i,j,*_ in edges)),len(labs),tuple(ext))
    return shape(title,dict(pos),edges,labs,set(ext),detail,family)

def figures():
    plates=defaultdict(list)
    src=read(HERE/'mixed_incidence.json')
    exact=read(HERE/'mixed_exact.json')['8+3; rotated']['3']
    shortv={'Y1_P':'Y1','Y2_P':'Y2','Pg_P':'Vpsi','DS[g]':'Dg','sg_P':'Vs','sea_P':'VV','gg':'Yg','3g':'3g'}
    for sequence,rows in src.items():
        typ,vs=sequence.split(':'); tags=[shortv.get(x,x) for x in vs.split('>')]
        variants={}
        for row in rows:
            key=(tuple((e[2],e[3]) for e in row['edges']),tuple(sorted((v,k,f) for (v,_),k,f in row['external'])))
            variants.setdefault(key,0);variants[key]+=1
        for j,((fields,ends),num) in enumerate(variants.items()):
            labs=['E' if typ=='E' else 'O']+tags
            s=make_ring(sequence.replace('_P','').replace('>',' / '),labs,
                        [f[0] for f in fields],[(v,short(f),f) for v,k,f in ends],detail=f'{num} Wick contraction'+('s' if num!=1 else ''),family=sequence)
            plates['mixed'].append(s)
            if j==0 and exact[sequence]!='0': plates['mixed_key'].append(s)
    lower_map=[]
    with gzip.open(data_file('mixed_spin_wick.jsonl.gz'),'rt') as src:
        for record in map(json.loads,src):
            if record['mode'] != 'ring' or record['order'] != 2:
                continue
            typ,sequence=record['sequence'].split(':')
            tags=[shortv.get(v,v) for v in sequence.split('>')]
            for wi,row in enumerate(record['wick']):
                if not row['amplitudes']:continue
                labs=['E' if typ=='E' else 'O',*tags]
                edges=[edge(i,(i+1)%len(labs),fields[2]) for i,fields in enumerate(row['edges'])]
                externals=[(vertex,short(f),f) for (vertex,_),k,f in sorted(row['external'],key=lambda x:x[1])]
                label=f'G{len(lower_map)+1:03}'
                lower_map.append([label,record['sequence'],wi])
                polys=[p[-1] for p in row['amplitudes']]
                plates['mixed_lower'].append(free_graph(label+'   '+sequence,labs,edges,externals,'order g2',record['sequence']))
                for leg,variable in ((0,'b'),(1,'c')):
                    if not any(variable+'1' in p or variable+'2' in p for p in polys):
                        continue
                    insert=len(labs)
                    attached=[(insert if i==leg else v,l,f) for i,(v,l,f) in enumerate(externals)]
                    v,_,f=externals[leg]
                    plates['mixed_lower'].append(free_graph(label+'   gluon on '+short(f),labs+['D'],
                        edges+[edge(v,insert,f)],attached+[(insert,'V','V')],'covariant derivative contact',record['sequence']))
    with gzip.GzipFile(str(data_file('mixed_lower_plates.jsonl.gz')),'wb',mtime=0) as out:
        for item in lower_map:out.write((json.dumps(item,separators=(',',':'))+'\n').encode())
    # Retain every other Wick placement, including zero-valued spin and colour projections.
    known=read(HERE/'mixed_ring_input.json')
    variants=defaultdict(list)
    with gzip.open(data_file('mixed_spin_wick.jsonl.gz'),'rt') as inp:
        for rec in map(json.loads,inp):
            order=rec['order'];seq=rec['sequence']
            for wi,row in enumerate(rec['wick']):
                if row['amplitudes'] and (rec['mode']!='ring' or seq in known[str(order)]):continue
                ids=tuple(e[2] for e in row['edges'])
                ends=tuple(sorted((v,k,f) for (v,_),k,f in row['external']))
                variants[rec['mode'],order,seq,ids,ends,bool(row['amplitudes'])].append(wi)
    other_map=[]
    for (mode,order,seq,fields,ends,on),ids in variants.items():
        typ,tail=seq.split(':')
        labels=([('E' if typ=='E' else 'O')] if mode=='ring' else [])+[shortv.get(v,v) for v in tail.split('>') if v]
        number=len(other_map)+1
        other_map.append([number,mode,order,seq,ids])
        title=f'M{number:04d}   '+seq.replace('_P','')
        detail=f'{len(ids)} Wick attachment'+('s' if len(ids)>1 else '')+('   nonzero before sum' if on else '   = 0')
        plates['mixed_other'].append(make_ring(title,labels,fields,[(v,short(f),f) for v,k,f in ends],
                                               detail=detail,family=seq))
    with gzip.GzipFile(str(data_file('mixed_other_plates.jsonl.gz')),'wb',mtime=0) as fp:
        for row in other_map:fp.write((json.dumps(row,separators=(',',':'))+'\n').encode())
    # The external scalar is a spectator when the antifield in the curvature
    # is evaluated on the one-loop gaugino equation of motion.
    for gauge in ('Vpsi','Vs'):
        for rev in (False,True):
            names=['Y1',gauge,'Y2'] if not rev else ['Y1','Y2',gauge]
            order=names.index('Y2');v=names.index(gauge)
            e=['LP' if (j==0)==(gauge=='Vpsi') else 'SP' for j in range(3)]
            for j in range(3):
                if v in (j,(j+1)%3):e[j]='LP' if gauge=='Vpsi' else 'SP'
                else:e[j]='SP' if gauge=='Vpsi' else 'LP'
            plates['mixed'].append(free_graph('Antifield / '+' / '.join(names),['O']+names,
                [edge(0,1,'F','K')]+[edge(j+1,(j+1)%3+1,e[j]) for j in range(3)],
                [(0,'phibar','SP'),(order+1,'Lb','F'),(v+1,'V','V')],'zero on the fixed-pairing witness','spectator'))
    plates['mixed'].append(free_graph('Restoring bracket',['O','CT'],[edge(0,1,'F','K')],
                        [(0,'phibar','SP'),(1,'Lb','F'),(1,'V','V')],'zero on the fixed-pairing witness','spectator'))
    for key,rows in read(HERE/'mixed_spectator_input.json').items():
        if not key.startswith('CT:'):continue
        vertices=key[3:].split('>');labs=[vertices[0],'Y1' if vertices[1]=='Y1_P' else 'Y2','Y2' if vertices[2]=='Y2_P' else 'Y1']
        fs=(['SP','LP','SP'] if vertices[0]=='DB[S]' else ['LP','SP','LP'])
        plates['mixed'].append(make_ring(key,labs,fs,[(0,'c','c'),(labs.index('Y1'),'L','F'),(labs.index('Y2'),'Lb','F')],
                     detail=f'{len(rows)} projected colour terms',family=key))
    for source,fn in [('O','opsig_b_b_matter'),('B','s0sig_b_b_matter_cut')]:
        raw=read(ROOT/'stage34/gauge_family/out'/(fn+'.json'))
        for key in raw['numerator_terms']:
            typ,kind,ins,c=key.split('|')
            if c=='un':continue
            ins=literal_eval(ins);labs=[source]; outs=[]
            sizes=3 if kind=='T' else 2
            for j in range(1,sizes+1):
                if j in ins:labs.append('dS')
                if j<sizes:
                    labs.append('I');outs.append(len(labs)-1)
            if kind=='T':
                a=[(v,str(k+1),'P') for k,v in enumerate(outs)]
            else:
                spec=int(kind[-1]);a=[(0,str(spec),'P'),(outs[0],str(3-spec),'P')]
            plates['gauge'].append(make_ring(f'{source}   {typ}   {kind}   cut {c}',labs,['P']*len(labs),a,{int(c)-1:'K'},
                        detail='insertions '+(', '.join(map(str,ins)) if ins else 'none'),family=key))
    # The full marked-family incidence, including zero placements.
    for source in ('O','B'):
        data=json.load(gzip.open(data_file('covariant_marked_'+source+'.json.gz'),'rt'))
        for kind,ins,c,m,rows in data['cuts']:
            n=3 if kind=='T' else 2
            labs=[source];ends=[]
            for j in range(1,n+1):
                if j in ins or (kind=='Q' and j==2 and 3 in ins):labs.append('dS')
                if j<n:
                    labs.append('4' if kind=='Q' else 'I');ends.append(len(labs)-1)
            if kind=='T':assign=[(v,str(i+1),'P') for i,v in enumerate(ends)]
            elif kind=='Q':assign=[(ends[0],str(i+1),'P') for i in range(2)]
            else:
                spec=int(kind[-1]);assign=[(0,str(spec),'P'),(ends[0],str(3-spec),'P')]
            # Both bubbles use layout line numbers 1 and 3.
            if kind in ('Q','B1'):
                vertex='4' if kind=='Q' else 'I'
                labs=[source]+(['dS'] if 1 in ins else [])+[vertex]+(['dS'] if 3 in ins else [])
                v=labs.index(vertex)
                assign=[(v,'1','P'),(v,'2','P')] if kind=='Q' else [(v,'0','P')]
            marks={c:'R'} if c==m else {c:'K',m:'M'}
            ident=f'{source} {kind} '+(','.join(map(str,ins)) or '-')+f'   {c} / {m}'
            plates['sigma_marks'].append(make_ring(ident,labs,['P']*len(labs),assign,marks,
                             f'{len(rows)} finite or pole field entries',ident))
    index={g['family']:g for g in plates['gauge'] if g['labels'][0]=='O'}
    marked_index={g['family']:g for g in plates['sigma_marks']}
    contacts=defaultdict(set)
    for line in gzip.open(data_file('covariant_external_contacts.jsonl.gz'),'rt'):
        part,family,key,leg,coeff=json.loads(line)
        if family=='marked':
            kind,ins,c,m=key
            ident=f'B {kind} '+(','.join(map(str,ins)) or '-')+f'   {c} / {m}'
        else:ident=key
        contacts[family,ident,leg].add(part)
    for (family,key,leg),parts in contacts.items():
        base=(index if family=='ordinary' else marked_index)[key]
        e=[(i,j,f,'H' if j in base['ext'] and base['labels'][j]==str(leg) else mark) for i,j,f,mark in base['edges']]
        assert sum(mark=='H' for i,j,f,mark in e)==1
        plates['sigma_contacts'].append(dict(base,edges=e,title=base['title']+f'   h({leg})',
                  detail=' + '.join(sorted(parts)),family=key))
    for key in read(HERE/'fan_window.json'):
        c,m=key.split('/');i=int(c[1])
        nodes={0:(10,4),1:(4,12),2:(10,15),3:(16,12),4:(1,16),5:(19,16)}
        es=[(0,1),(0,2),(0,3),(1,2),(2,3)]
        E=[edge(a,b,'P',('R' if m=='R' else 'K') if j==i else ('M' if m=='L'+str(j) else '')) for j,(a,b) in enumerate(es)]
        E += [edge(1,4),edge(3,5)]
        plates['fans'].append(shape(key,nodes,E,{0:'O',1:'',2:'',3:'',4:'f',5:'f'},{4,5},family=key))
    for key,record in read(HERE/'fan_dressings.json').items():
        for j,forest in enumerate(record['forests']):
            inner=forest['insertion'];triangle=forest['triangle'];c,m=key.split('/')
            outer=[k for k in range(5) if k not in triangle]
            marks={}
            if inner=='s1':marks[outer.index(int(m[1:]))]='M'
            spectator=1 if 0 in triangle else 2
            plates['fan_sub'].append(make_ring(key+'   '+inner,[inner,'I'],['P','P'],
                        [(0,str(spectator),'P'),(1,str(3-spectator),'P')],marks,
                        'triangle '+','.join(map(str,triangle))+' / outer '+','.join(map(str,outer)),key))
    two=read(HERE/'two_site_incidence.json')
    wick_planes=[json.loads(line) for line in gzip.open(data_file('two_site_plane_wick.jsonl.gz'),'rt')]
    forest_map=[]
    for j,g in enumerate(two):
        verts=['O']+list(g['vertices']); labs=[{2:'O',3:'O3',4:'O4'}[g['arity']]]+['4' if g['vertices'][v]==4 else '' for v in verts[1:]]
        E0=[(verts.index(a[0]),verts.index(b[0])) for a,b in g['edges']]
        assign=[(verts.index(g['external'][k]),n,'P') for k,n in zip(('E',"E'"),('1','2'))]+[(0,'Z','P')]
        cols=[''.join(map(str,g['colours'][str(tuple(a))])) for a,b in g['edges']]
        detail='faces '+', '.join(cols)
        base=free_graph(f'T{j+1:02}',labs,[edge(*ab) for ab in E0],assign,detail,f'T{j+1:02}')
        plates['two'].append(base)
        for c,m in product(range(len(E0)),repeat=2):
            E=[edge(a,b,'P',('R' if c==m else 'K') if n==c else ('M' if n==m else '')) for n,(a,b) in enumerate(E0)]
            plates['two_marks'].append(dict(base,title=f'T{j+1:02}   L{c} / '+('R' if c==m else 'L'+str(m)),edges=E+base['edges'][len(E):]))
        from two_site_forests import groups
        route=wick_planes[j]['route'];assert wick_planes[j]['index']==j
        for outer in groups(route):
            inner=[i for i in range(len(E0)) if i not in outer]
            collapsed={v for i in inner for v in E0[i]}
            mapping={v:0 for v in collapsed}
            kept=[i for i in range(len(verts)) if i not in collapsed]
            mapping.update({v:i+1 for i,v in enumerate(kept)})
            attach=[(mapping[v],label,f) for v,label,f in assign]
            variants={}
            for c,m in product(range(len(E0)),repeat=2):
                if c in inner:
                    local='R' if c==m else 'KM' if m in inner else 'K'
                else:local='M' if m in inner else 'P'
                decorations=tuple(('R' if c==m else 'K') if e==c else 'M' if e==m else '' for e in outer)
                ident=(local,decorations)
                if ident not in variants:
                    number=len(plates['two_sub'])+1;variants[ident]=number
                    es=[edge(mapping[E0[e][0]],mapping[E0[e][1]],'P',d) for e,d in zip(outer,decorations)]
                    detail='short '+','.join(map(str,inner))+'   outer '+','.join(map(str,outer))
                    label=('O' if 0 in collapsed else 'I')+'['+local+']'
                    plates['two_sub'].append(free_graph(f'H{number:04}   T{j+1:02}',[label]+[labs[v] for v in kept],
                                             es,attach,detail,f'T{j+1:02}'))
                forest_map.append([j+1,c,m,inner,variants[ident]])
    with gzip.GzipFile(str(data_file('two_site_forest_plates.jsonl.gz')),'wb',mtime=0) as out:
        for row in forest_map:out.write((json.dumps(row,separators=(',',':'))+'\n').encode())
    for seg,a,b,kind,raw,val in read(HERE/'two_site_checks.json')['coincident_source_tadpoles']:
        plates['source_tad'].append(free_graph(a+' / '+b+' at the source',['O'],[edge(0,0,'P','M')],
                     [(0,'Z','P')],raw+'   /   integral = '+val,'source tadpole'))
    plates['two_local'].append(free_graph('Finite composite vertex',['CT'],[],
                [(0,'1','P'),(0,'2','P')],'finite coefficient retained','two-letter local terms'))
    for side in (1,2):
        plates['two_local'].append(free_graph('Local action on letter '+str(side),
                ['O','J2'],[edge(0,1)],[(1,str(side),'P'),(0,str(3-side),'P')],
                'local BV bracket / other letter emitted at O','two-letter local terms'))
    for rec in read(HERE/'bulk_one_point.json'):
        if rec['segment']!=1:continue
        line=rec['line'];section='bulk_ordinary' if line in ('P','K') else 'bulk'
        title={'P':'uncut','K':'heat cut','Pp':'marked propagator','R':'boundary cut'}[line]
        mark={'K':'K','R':'R','Pp':'M'}.get(line,'')
        plates[section].append(make_ring('One-field tadpole   '+title,['I'],['P'],[(0,'1','P')],
                                {0:mark},'incoming momentum zero / integral zero','one-field tadpole'))
    for groups in [[['1'],['2']],[['1','2']],[['2','1']],[['1'],['2'],['3']],[['1','2'],['3']],[['2','3'],['1']],[['3','1'],['2']]]:
        n=len(groups)
        # k_j connects the vertex before j to vertex j, cyclically.
        ordinary_marks=[('uncut',{})]+[(f'cut {c}',{(c-1)%n:'K'}) for c in range(n)]
        for text,marks in ordinary_marks:
            plates['bulk_ordinary'].append(make_ring(' | '.join(''.join(a) for a in groups)+'   '+text,
                    ['4' if len(a)==2 else '' for a in groups],['P']*n,
                    [(v,e,'P') for v,a in enumerate(groups) for e in a],marks,'ordinary bulk graph'))
        for c,m in product(range(n),repeat=2):
            marks={(c-1)%n:('R' if c==m else 'K')}
            if m!=c:marks[(m-1)%n]='M'
            title=' | '.join(''.join(a) for a in groups)+'     '+str(c)+' / '+('R' if c==m else str(m))
            plates['bulk'].append(make_ring(title,['4' if len(a)==2 else '' for a in groups],['P']*n,
                  [(v,e,'P') for v,a in enumerate(groups) for e in a],marks, family=str(groups)))
    for leg in (1,2,3):
        other=[(leg%3)+1,((leg+1)%3)+1]
        for tag in ('F','J'):
            plates['bulk_trees'].append(free_graph(f'{tag}   external {leg}',[tag,'I'],[edge(0,1,'P','K')],
                [(0,str(leg),'P')]+[(1,str(j),'P') for j in other],'quadratic local vertex','cubic graft'))
        for kernel in ('K','R'):
            for loop in ('bubble','tadpole 12','tadpole 21','counterterm'):
                if loop=='bubble':
                    E=[edge(0,1),edge(1,0),edge(1,2,'P',kernel)];labs=['','','I'];j=2
                elif loop.startswith('tadpole'):
                    E=[edge(0,0),edge(0,1,'P',kernel)];labs=['4','I'];j=1
                else:
                    E=[edge(0,1,'P',kernel)];labs=['CT','I'];j=1
                plates['bulk_trees'].append(free_graph(f'{loop}   {kernel}   external {leg}',labs,E,
                    [(0,str(leg),'P')]+[(j,str(x),'P') for x in other],
                    'finite heat contact' if kernel=='K' else 'finite boundary contact','heat contact'))
    four=[json.loads(line) for line in gzip.open(data_file('four_field_cuts.jsonl.gz'),'rt')]
    for row in four:
        if row['segment']!=1:continue
        groups4=row['groups'];n=len(groups4)
        for cm,entries in row['values'].items():
            c,m=cm.split('/');c=int(c);m=None if m=='None' else int(m)
            marks={(c-1)%n:('R' if c==m else 'K')}
            if m is not None and m!=c:marks[(m-1)%n]='M'
            boundary=' | '.join(''.join(k[1:] for k in gs) for gs in groups4)
            plates['bulk_four'].append(make_ring(boundary+'   '+cm,['4' if len(gs)==2 else '' for gs in groups4],
                ['P']*n,[(i,p[1:],'P') for i,gs in enumerate(groups4) for p in gs],marks, family=boundary))
    for i in range(4):
        order=[str(1+(j+i)%4) for j in range(4)]
        for size in (2,3):
            for tag in ('F','J'):
                plates['bulk_four'].append(free_graph(tag+'   '+''.join(order[:size]),
                      [tag,'4' if size==3 else 'I'],[edge(0,1,'P','K')],
                      [(1,k,'P') for k in order[:size]]+[(0,k,'P') for k in order[size:]],'local vertex on a tree edge','graft'))
    # Each surviving bulk valence has a separate cut/mark census on the oriented face.
    bounds = {(r['segment'], tuple(map(tuple, r['groups']))): r['bounds']
              for r in read(HERE/'bulk_degrees.json') if r.get('legs') in (5,6)}
    for (seg,groups), first in bounds.items():
        if seg != 1: continue
        n = len(groups)
        attach = [(i, k[1:], 'P') for i,grp in enumerate(groups) for k in grp]
        title = ' | '.join(''.join(k[1:] for k in grp) for grp in groups)
        for (c,m,v),(d,h,w) in zip(first,bounds[2,groups],strict=True):
            assert (c,m)==(d,h)
            marks={(c-1)%n:'R' if c==m else 'K'}
            if m is not None and m!=c:marks[(m-1)%n]='M'
            cap = lambda x: 'empty' if x is None else str(x)
            name=title+f'    {c} / '+('ordinary' if m is None else 'R' if c==m else str(m))
            plates['bulk_higher'].append(make_ring(name,['4' if len(grp)==2 else '' for grp in groups],
                ['P']*n,attach,marks,'external degree, segments 1 and 2: '+cap(v)+', '+cap(w),title))
    # A local vertex of arity n+2-v attaches to the classical vertex of arity v.
    for count in (5,6,7):
        names=tuple(str(j+1) for j in range(count))
        for size in (2,3):
            for mark in ('F','J'):
                for j in range(count):
                    order=names[j:]+names[:j]
                    detail='local '+str(count+1-size)+'-field vertex on the heat edge'
                    plates['bulk_higher_grafts'].append(free_graph(mark+'    '+''.join(order[:size]),
                        [mark,'4' if size==3 else 'I'],[edge(0,1,'P','K')],
                        [(1,k,'P') for k in order[:size]]+[(0,k,'P') for k in order[size:]],detail,'local graft'))
    # Every coloured output placement and every propagator cut for both gluon orders.
    for order in ('34','43'):
        for pair in combinations(range(4),2):
            it,jt=iter('12'),iter(order)
            bnd=tuple(next(it) if i in pair else next(jt) for i in range(4))
            def parts(a):
                if not a:yield ()
                for n in range(1,min(2,len(a))+1):
                    for gs in parts(a[n:]):yield (a[:n],)+gs
            for left in range(1+int(bnd[0] in '34')):
                for right in range(1+int(bnd[-1] in '34')):
                    for grps in parts(bnd[left:len(bnd)-right]):
                        n=len(grps)+1
                        assn=[(v,f,'V' if f in '34' else 'P') for v,g in enumerate(grps,1) for f in g]
                        if left:assn.append((0,bnd[0],'V'))
                        if right:assn.append((0,bnd[-1],'V'))
                        label=''.join(bnd)+'   '+'-'.join(''.join(g) for g in grps)
                        family=(('left ' if left else '')+('right ' if right else '')+'curvature') if left or right else 'linear sources'
                        for c in range(n):
                            sg=make_ring(label+f'   k{c+1}', ['O']+['4' if len(g)==2 else '' for g in grps],['P']*n,assn,{c:'K'},family)
                            plates['polygons'].append(sg)
                            if c==0 and bnd==tuple('3412') and right==0:plates['polygon_key'].append(sg)
    seen=set()
    for row in map(json.loads,gzip.open(data_file('standard_spectators.jsonl.gz'),'rt')):
        gs=row['groups'];n=1+len(gs);source=row['spectator'];side=row['spectator_side']
        b=''.join(k[1:] for k in row['boundary']);key=(b,side,tuple(map(len,gs)),len(source))
        if key in seen:continue
        seen.add(key)
        attach=[(0,k[1:],'V' if k in ('p3','p4') else 'P') for k in source]
        attach.extend((j,k[1:],'V' if k in ('p3','p4') else 'P') for j,grp in enumerate(gs,1) for k in grp)
        for cut in range(n):
            title=b+'   '+side+'   k'+str(cut+1)
            detail='spectator '+','.join(k[1:] for k in source)+'   '+' | '.join(''.join(p[1:] for p in grp) for grp in gs)
            plates['spectators'].append(make_ring(title,['O']+['4' if len(grp)==2 else '' for grp in gs],['P']*n,
                         attach,{cut:'K'},detail,side))
    dr=json.load(gzip.open(HERE/'dr_catalogue.json.gz','rt'))
    for i,g in enumerate(dr['diagrams']):
        labs=['O']+[compact_term(t) for t in g['vertices'][1:]]
        title=f'D{i+1:04}   '+g['word']+'   ('+str(g['multiplicity'])+')'
        assn=[(v,str(k+1)+short(f),f) for k,v,f in g['external']]
        family=g['word'];detail=physics_name(g['vertices'][0])
        children=g['forests']
        if children:
            detail+=' / '+', '.join(f'C{j+1:03d}' for j in children)
        sg=free_graph(title,labs,[edge(a,b,f) for a,b,f in g['edges']],assn,detail,family)
        sg['ledger_id']=i;plates['dr'].append(sg)
    for i,g in enumerate(dr['forests']):
        labs=['CT']+[compact_term(t) for t in g['vertices'][1:]]
        assn=[(v,str(k+1)+short(f),f) for k,v,f in g['external']]
        label=g['vertices'][0]
        kind='pole and internal-hat finite projector' if 'finite' in label else 'pole projector'
        if label.endswith('_scaleless'):
            kind+=' / scaleless integral = 0'
        plates['forests'].append(free_graph(f'C{i+1:03d}',labs,[edge(a,b,f) for a,b,f in g['edges']],assn,kind,'contracted subgraph'))
    with gzip.open(data_file('dr_finite_composite.jsonl.gz'),'rt') as src:
        for rec in map(json.loads,src):
            names,edges,ext=rec['drawing']
            labs=['B']+[compact_term(n) for n in names[1:]]
            assign=[(v,str(k+1)+short(f),f) for k,v,f in ext]
            title=f'B{rec["id"]:03}   '+rec['channel']+'   '+rec['source_term']
            plates['dr_finite'].append(free_graph(title,labs,[edge(a,b,f) for a,b,f in edges],assign,
                                        physics_name(names[0])+'   = 0',rec['channel']))
    return plates

def geometries(plates):
    style_ids={};topologies={};serial={}
    for section,groups in plates.items():
        serial[section]=[]
        for g in groups:
            nodes=g['nodes'];ext=g['ext'];E=g['edges']
            endpoints=[(i,j) for i,j,_,_ in E]
            deg=Counter(v for e in endpoints for v in e)
            topo_key=(tuple(deg[i] for i in nodes),tuple(endpoints))
            if topo_key not in topologies:
                topologies[topo_key]=dict(degrees=[deg[i] for i in nodes],coordinates=[list(map(float,p)) for p in nodes.values()],edges=endpoints)
            totals=Counter(tuple(sorted((i,j))) for i,j in endpoints);done=Counter()
            edges=[]
            for n,(i,j,f,mark) in enumerate(E):
                pair=tuple(sorted((i,j))); multiplicity=totals[pair]
                a,b=np.array(nodes[i]),np.array(nodes[j])
                height=(done[pair]-(multiplicity-1)/2)*.82*(1 if i<=j else -1)
                done[pair]+=1
                D=float(np.linalg.norm(b-a));size=max(3,round(D))
                loop=i==j
                if loop:
                    radial=a-np.array([10,10])
                    unit=-radial/np.linalg.norm(radial) if np.linalg.norm(radial)>.2 else np.array((0.,-1.))
                    # Aim a tadpole into the largest free angular sector.
                    opts=[np.array(nodes[v])-a for v in nodes if v!=i and np.linalg.norm(np.array(nodes[v])-a)>.1]
                    if opts:unit=min((polar(k) for k in range(0,360,15)),key=lambda v:max(np.dot(v,q)/np.linalg.norm(q) for q in opts))
                    b=a+unit*5.8;D=5.8;size=6
                st=style(f);arrow=int(st=='c')
                # FeynArts' directed ghost curve retains the charge flow.
                key=(st,size,'loop' if loop else round(height,3),arrow)
                if key not in style_ids:style_ids[key]=len(style_ids)
                edges.append(dict(a=a.tolist(),b=b.tolist(),style=style_ids[key],type=st,hat=f.endswith('h'),mark=mark,h=height,loop=loop,external=i in ext or j in ext))
            serial[section].append(dict(title=g['title'],detail=g['detail'],family=g['family'],edges=edges,
                nodes=[[list(map(float,nodes[k])),v,k in ext] for k,v in g['labels'].items()]))
    (HERE/'figure_geometry.json').write_text(json.dumps(dict(topologies=list(topologies.values()),
        styles=[[a,b,[b,0] if c=='loop' else c,d] for a,b,c,d in style_ids]),separators=(',',':')))
    with gzip.open(HERE/'figure_panels.json.gz','wt') as out:json.dump(serial,out,separators=(',',':'))
    print({k:len(v) for k,v in serial.items()},len(topologies),len(style_ids),flush=True)

TITLES={'mixed':'Mixed representations at third order','gauge':'The curvature pair across covariant gauges',
 'fans':'The eight marked fan graphs','two':'Two-site ribbon graphs','two_marks':'Two-site graphs with the cut and marked line',
 'bulk':'Marked one- through three-field bulk graphs','polygons':'Two external gluons in standard gauge',
 'bulk_higher':'Five- and six-field bulk cuts','bulk_higher_grafts':'Grafts at five through seven fields',
 'two_local':'Finite local vertices on a two-letter word',
 'dr':'Two-loop BMHV contractions','forests':'One-loop counterterm insertions','mixed_key':'Mixed representations','polygon_key':'Standard gauge'}
TITLES.update(sigma_contacts='Finite external contractions across covariant gauges',sigma_marks='Marked lines across covariant gauges',fan_sub='One-loop insertions in the outer fan bubble',
              source_tad='Coincident contractions at the two-site source',bulk_trees='Cubic grafts and heat-kernel contacts')
TITLES.update(mixed_other='Other mixed-matter Wick placements',bulk_ordinary='Ordinary one- through three-field bulk graphs',mixed_lower='Lower matter graphs and their covariant completions',dr_finite='Finite glueball counterterm in the word graphs',two_sub='Contracted one-loop subgraphs of two-site words',bulk_four='Four-field bulk cuts and tree attachments',spectators='Two external gluons with a spectator letter')
INFO={'mixed':'E is the evanescent operator insertion. O accompanies a bulk defect Dg. Y1 and Y2 are the two Yukawa vertices.',
 'two_local':'CT is the finite composite insertion. J2 is the two-loop local action. Its internal edge pairs a field and an antifield.',
 'gauge':'O is the curvature pair. B is its classical variation. dS is the two-point supersymmetry vertex. The cut is red.',
 'fans':'L0, L1, L2 are the left, central and right spokes. L3 and L4 are the left and right rails. Blue dashes denote R.',
 'two':'1 and 2 are the ordered outputs. An output attached to O is a spectator. Z fixes the open colour component.',
 'two_marks':'Red slash marks the cut, blue marks the second line, dashed blue replaces the cut. Z is the spectator.',
 'bulk':'Numbers on external legs denote their incoming momenta. Blue dashes denote the boundary kernel.',
 'polygons':'1 and 2 are the projected outputs, 3 and 4 the gluons. O is the source. A 4 marks a quartic vertex.',
 'dr':'O is the source, D the bulk defect and M the mixing vertex. C numbers identify contracted subgraphs.',
 'bulk_higher':'Each cyclic group is one action vertex. The two degree bounds refer to the two gauge-path segments.',
 'bulk_higher_grafts':'The number above the tree identifies the fields on the classical vertex. Vanishing local coefficients give zero grafts.',
 'forests':'CT is the contracted subgraph. Red dashes mark an evanescent gluon. Parent panels carry the C number.'}
INFO.update(sigma_contacts='Violet marks the external fibre propagator. The two orders of the external legs are averaged.',sigma_marks='The first index is the cut, the second the mark. Equal indices give the boundary kernel.',
            fan_sub='The triangle on the listed edges contracts to the local insertion at the left vertex.',
            source_tad='The displayed numerator is odd in the independent loop momentum of the coincident contraction.',
            bulk_trees='F and J are the quadratic local vertices. K and R are the heat and boundary kernels on the tree edge.')
def render():
    panels=json.load(gzip.open(HERE/'figure_panels.json.gz','rt'));curves=read(HERE/'figure_curves.json');geo=read(HERE/'figure_geometry.json')
    W,H=A4
    def draw(c,g,x,y,w,h):
        c.saveState()
        sz=min((h-25)/21.5,(w-14)/22)
        ox=x+w/2-10*sz;oy=y+13+(h-23-20*sz)/2
        def to(p):return ox+p[0]*sz,oy+p[1]*sz
        for e in g['edges']:
            k=e['style'];pts=curves[k];t=e['type'];mark=e['mark']
            a,b=np.array(e['a']),np.array(e['b']);d=b-a
            m=np.array([[d[0],-d[1]],[d[1],d[0]]])/geo['styles'][k][1]
            col={'K':'#a22a40','M':'#155387','R':'#155387','H':'#794898'}.get(mark,'#434448' if not e['hat'] else '#af3651')
            c.setStrokeColor(col);c.setFillColor(col);c.setLineWidth((1.25 if mark else .58))
            c.setDash([2.7,1.7] if mark=='R' or e['hat'] else ([2.7,1.6] if t=='S' else ([.8,1.4] if t=='c' else [])))
            for polygon,key in [(False,'lines'),(True,'polygons')]:
                for line in pts[key]:
                    v=np.asarray(line)@m.T+a;path=c.beginPath();path.moveTo(*to(v[0]))
                    for pt in v[1:]:path.lineTo(*to(pt))
                    if polygon:path.close()
                    c.drawPath(path,fill=int(polygon),stroke=1)
            c.setDash([])
            if mark=='K':
                mid=a+d/2+e['h']*np.array([d[1],-d[0]])/2 if not e['loop'] else b
                norm=d/np.linalg.norm(d);v=np.array([-norm[1],norm[0]])+.34*norm
                c.line(*to(mid-.68*v),*to(mid+.68*v))
        for pos,label,ext in g['nodes']:
            px,py=to(pos); c.setStrokeColor('#202b38');c.setFillColor('#202b38')
            if ext:
                c.setFont('Helvetica-Bold',6.2);c.setFillColor('white')
                tw=c.stringWidth(label,'Helvetica-Bold',6.2);c.rect(px-tw/2-1,py-3.3,tw+2,6.5,stroke=0,fill=1)
                c.setFillColor('#202b38');c.drawCentredString(px,py-2.1,label)
            elif label:
                rad=max(3.3,1.55*len(label)+1.0);c.setFillColor('white');c.circle(px,py,rad,fill=1,stroke=1)
                c.setFillColor('#172432');c.setFont('Helvetica-Bold',5.1);c.drawCentredString(px,py-1.8,label)
            else:c.circle(px,py,1.45,fill=1,stroke=0)
        c.setFillColor('#202b38');c.setFont('Helvetica-Bold',min(7.7,1.65*(w-6)/max(1,len(g['title']))));c.drawCentredString(x+w/2,y+h-8,g['title'])
        c.setFont('Helvetica',min(6.6,1.7*(w-5)/max(1,len(g['detail']))));c.drawCentredString(x+w/2,y+2.5,g['detail'])
        c.restoreState()
    for name,rows in panels.items():
        if name.endswith('_key') or name=='fans' or name=='two':
            nc=4;nr=math.ceil(len(rows)/nc);w=142;h=104
            c=Canvas(str(PDF/(name+'.pdf')),pagesize=(nc*w,nr*h),pageCompression=1,invariant=1)
            for i,g in enumerate(rows):draw(c,g,i%nc*w,(nr-1-i//nc)*h,w,h)
            c.showPage();c.save()
    c=Canvas(str(PDF/'atlas.pdf'),pagesize=A4,pageCompression=1,invariant=1)
    c.setTitle('Wick contractions and marked graphs')
    INFO.update(mixed_other='M labels a set of Wick attachments with the displayed field incidence. Each amplitude is in the spin ledger.',
                bulk_ordinary='The uncut ring and each individual heat cut are shown. External numbers label incoming fields.',
                mixed_lower='The g2 diagram is followed by the external-gluon contacts on its differentiated legs.',
                dr_finite='B denotes the finite two-curvature insertion. All projected Laurent coefficients vanish on each panel.',
                two_sub='H is the contracted graph, T its parent. Brackets give the cut or mark inside the local insertion.',
                bulk_four='1 to 4 label the external fields. F and J are the ordinary and marked local vertices.',
                spectators='Both loop legs at O belong to a single curvature. External fields at O belong to the spectator letter.')
    sections=[]; first_page=1
    for name in ('mixed','mixed_lower','mixed_other','gauge','sigma_marks','sigma_contacts','fans','fan_sub','two','two_marks','two_sub','source_tad','two_local','bulk_ordinary','bulk','bulk_trees','bulk_four','bulk_higher','bulk_higher_grafts','polygons','spectators','dr','forests','dr_finite'):
        rows=panels[name]; nc,nr=4,6;count=nc*nr
        last_page=first_page+math.ceil(len(rows)/count)-1
        sections.append((name,TITLES[name],first_page,last_page,len(rows)))
        first_page=last_page+1
        for start in range(0,len(rows),count):
            c.bookmarkPage(name+'_'+str(start));
            if start==0:c.addOutlineEntry(TITLES[name],name+'_'+str(start))
            c.setFont('Times-Bold',16);c.drawString(34,H-34,TITLES[name])
            c.setFont('Helvetica',7.7);c.drawString(34,H-49,INFO[name])
            c.setFont('Helvetica',7);c.drawRightString(W-34,24,f'{start+1}--{min(start+count,len(rows))} / {len(rows)}')
            w=(W-52)/nc;h=(H-88)/nr
            for i,g in enumerate(rows[start:start+count]):
                draw(c,g,26+(i%nc)*w,H-59-(i//nc+1)*h,w,h)
            c.showPage()
    c.save()
    with (PDF/'atlas_sections.tex').open('w') as out:
        for name,title,lo,hi,_ in sections:
            out.write(r'\includepdf[pages={'+str(lo)+'-'+str(hi)+r'},pagecommand={},pagecommand*={\pdfbookmark[3]{'+
                      title+r'}{graphs-'+name.replace('_','-')+r'}}]{feynarts/marked_graphs/atlas.pdf}'+'\n')
    (HERE/'atlas_index.json').write_text(json.dumps([dict(section=k,title=t,first=a,last=b,panels=n)
        for k,t,a,b,n in sections],indent=2)+'\n')
if __name__=='__main__':
    if sys.argv[1]=='prepare':geometries(figures())
    elif sys.argv[1]=='render':render()
