"""Run from the package root after installing cubit. Requires R/pkgdown, Pandoc, Python/lxml."""
from pathlib import Path
from lxml import html as H
from html import escape
import re, json, shutil, subprocess, sys, csv
P=Path('pkgdown')
D=Path('docs')
D.mkdir(exist_ok=True)
if '--reuse' not in sys.argv:
    subprocess.run(['Rscript','-e','pkgdown::build_articles(lazy=FALSE)'],check=True)
repo='https://github.com/ringku09/cubit'
version=re.search('Version: (.*)',Path('DESCRIPTION').read_text())[1]
for asset in ['styles.css','app.js','mark.svg']:
    shutil.copy(P/asset,D/asset)
sections=['Getting started','Comparative analysis','Genome maps']
keys=['getting-started','comparative-analysis','genome-maps']
desc=['Check coding sequences, read FASTA files and interpret a codon table.',
      'Compare samples with log ratios, ordination and bootstrap intervals.',
      'Map coding features and quantitative tracks across five genome layouts.']
sections.append('Statistical tests')
keys.append('statistical-tests')
desc.append('Choose a null model, compare groups and test whole codon profiles.')
nav=[('index','Overview'),('getting-started','Guides'),('reference','Reference'),('gallery','Gallery')]
def page(key,title,body):
    active=keys[0] if key in keys else key
    links=''.join('<a '+('aria-current="page" ' if k==active else '')+f'href="{k}.html">{v}</a>' for k,v in nav)
    (D/(key+'.html')).write_text(f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><title>{title} · cubit</title>
<meta name="viewport" content="width=device-width, initial-scale=1">
<link rel="icon" href="mark.svg"><link rel="stylesheet" href="styles.css"><script defer src="app.js"></script></head>
<body><a class="skip" href="#main">Skip to content</a>
<header><div class="wrap bar"><a href="index.html" class="brand"><img src="mark.svg" width="38" height="38" alt="">cubit</a><span class="version">v{version}</span>
<nav>{links}</nav><button class="search" aria-label="Search documentation"><svg viewBox="0 0 24 24" width="20" height="20" fill="none" stroke="currentColor" stroke-width="2"><circle cx="10" cy="10" r="7"/><path d="m15 15 6 6"/></svg><span>Search</span><kbd>/</kbd></button><a class="git" href="{repo}">GitHub ↗</a></div></header>
<main id="main">{body}</main><footer><div class="wrap"><b>cubit</b> &nbsp; · &nbsp; Md. Masud Rana <a href="{repo}">GitHub repository ↗</a></div></footer>
<dialog id="finder" aria-label="Search documentation"><div class="findbar"><input id="query" type="search" aria-label="Search guides and functions" placeholder="Search guides and functions"><button id="close" aria-label="Close search">×</button></div><div id="matches"></div></dialog>
<dialog id="viewer" aria-label="Enlarged figure"><button aria-label="Close figure">×</button><img alt="Enlarged figure"></dialog>
</body></html>""")
# Use R's help renderer for all function text, links and examples.
subprocess.run(['Rscript','pkgdown/reference.R'],check=True)
signatures={}
brief={}
topics={}
for rd in Path('man').glob('*.Rd'):
    source=rd.read_text()
    n=re.search(r'\\name\{([^}]+)\}',source)[1]
    doc=H.parse(str(Path('.pkgdown-output/help',rd.stem+'.html')),parser=H.HTMLParser(encoding='utf-8'))
    topics[n]={h.text_content():h.getnext() for h in doc.xpath('//h3')}
    assert {'Usage','Value','Examples'} <= topics[n].keys(),n
    brief[n]=' '.join(doc.xpath('//h2')[0].text_content().split())
    signatures[n]=topics[n]['Usage'].text_content().strip()
assert set(signatures)==set(re.findall(r'export\((.+)\)',Path('NAMESPACE').read_text()))
search=[]
def add(t,detail,url):search.append([t,detail,url])
def render(n):return H.tostring(n,encoding='unicode',method='html')
def norm(t):return ' '.join(t.split())
def extract(path):
    h=H.parse('.pkgdown-output/'+path+'.html',parser=H.HTMLParser(encoding='utf-8'))
    art=h.xpath('//*[contains(concat(" ",normalize-space(@class)," ")," contents ")]')[0]
    for n in art.xpath('.//*[contains(@class,"page-header")] | .//script | .//a[@class="anchor"]'):n.drop_tree()
    for a in art.xpath('.//a[@href]'):
        name=a.text_content().split('(')[0]
        if name in signatures:a.set('href','reference.html#'+name)
        elif not a.get('href').startswith(('https://','#')):a.drop_tag()
    for n in art.xpath('.//img'):
        p=Path('.pkgdown-output',path).parent/n.get('src')
        shutil.copy(p,D/p.name)
        n.set('src',p.name)
    return art
for idx,key in enumerate(keys):
    art=extract('articles/'+key)
    add(sections[idx],desc[idx],key+'.html')
    toc=''
    for h in art.xpath('.//h2|.//h3'):
        t=norm(h.text_content())
        anchor=h.get('id') or h.getparent().get('id')
        toc+=f'<a class="{h.tag}" href="#{anchor}">{t}</a>'
        add(t,sections[idx],key+'.html#'+anchor)
    side=''.join(f'<a href="{k}.html" class="{"current" if k==key else ""}">{i+1:02} &nbsp; {sections[i]}</a>' for i,k in enumerate(keys))
    nxt=keys[idx+1] if idx<len(keys)-1 else 'gallery'
    name=sections[idx+1] if idx<len(keys)-1 else 'Plot gallery'
    page(key,sections[idx],f"""<div class="wrap reading"><aside><b>Guides</b>{side}<b>On this page</b>{toc}</aside>
    <article><div class="eyebrow">Guide 0{idx+1} &nbsp;/&nbsp; 04</div><h1>{sections[idx]}</h1><a href="{repo}/blob/main/vignettes/{key}.Rmd">View R Markdown ↗</a>
    {render(art)}<a class="primary" href="{nxt}.html">Next · {name} →</a></article></div>""")
groups={'sequence-input':'Input and quality control','composition':'Nucleotide composition','codon-indices':'Codon usage indices','comparative-statistics':'Comparative statistics','analysis-plots':'Statistical plots','genome-display':'Genome visualization'}
groups.update({'study-sequences':'Sequence and gene order tools','landmarks':'Landmark geometry','phylogeny':'Phylogenetic analysis','publication':'Publication graphics','expression-heatmaps':'Expression heatmaps'})
groups.update({'gene-matching':'Gene names and validation','selected-genes':'Selected gene panels','gene-recovery':'Reference-guided recovery'})
tests={'codon-tests':'Synonymous codon tests','group-tests':'Group comparisons and correlations','profile-tests':'Regression and multivariate tests'}
groups['study-plots']='Comparative graphics and phylogeny'
groups.update({'record-audit':'GenBank and quality control','comparisons':'Codon comparisons','workflow':'Reports and export'})
groups.update({'comparative-extensions':'Windows, RSCU and gene sets','extended-indices':'Additional codon indices','package-bridges':'Package integrations'})
groups.update(tests)
groups.update({'genome-collections':'CDS collections and shared genes','codon-context':'Codon pairs and reading frame','profile-summary':'Bias, clustering and uncertainty','optimization-evaluation':'Auditing supplied sequences'})
ref=side=''
for stem,g in groups.items():
    src=Path('R',stem+'.R').read_text()
    names=[k for k in re.findall(r'^([A-Za-z_0-9.]+)\s*<-\s*function',src,re.M) if k in signatures]
    side+=f'<a href="#topic-{stem}">{g}</a>'
    ref+=f'<section class="group" id="topic-{stem}"><h2>{g}</h2>'
    for n in names:
        add(n+'()',brief[n],'reference.html#'+n)
        topic=topics[n]
        params=''
        if 'Arguments' in topic:
            for key,desc_node in (row.xpath('./td') for row in topic['Arguments'].xpath('.//tr')):
                params+=f'<dt>{escape(norm(key.text_content()))}</dt><dd>{escape(norm(desc_node.text_content()))}</dd>'
        notes=''
        for heading in ['Details','Value','Examples','References','See Also']:
            if heading in topic:
                content=topic[heading]
                notes+=f'<h3>{heading}</h3>'
                while content is not None and content.tag!='h3':
                    notes+=render(content)
                    content=content.getnext()
        if stem in tests:
            notes+='<p><a href="statistical-tests.html">See worked examples →</a></p>'
        ref+=f'<details id="{n}"><summary><code>{n}()</code> {escape(brief[n])}</summary><pre><code>{escape(signatures[n])}</code></pre><dl>{params}</dl>{notes}<a href="{repo}/blob/main/R/{stem}.R">View source ↗</a></details>'
    ref+='</section>'
assert ref.count('<details')==len(signatures)
# Link the versioned feature audit to the same help topics as the reference.
with (P/'comparison.csv').open(encoding='utf-8') as stream:
    header,*rows=csv.reader(stream)
matrix='<thead><tr>'+''.join('<th scope="col">'+escape(v)+'</th>' for v in header)+'</tr></thead><tbody>'
for row in rows:
    assert len(row)==len(header)
    matrix+='<tr><th scope="row">'+escape(row[0])+'</th>'
    matrix+=''.join('<td>'+escape(x)+'</td>' for x in row[1:-1])
    entries=row[-1].split()
    assert all(v in signatures or v=='None' for v in entries)
    matrix+='<td>'+' '.join(f'<a href="reference.html#{v}">{v}</a>' for v in entries if v!='None')+'</td></tr>'
matrix+='</tbody>'
page('comparison','Feature comparison',f"""<article class="wrap audit">
<h1>Codon usage workflows in four R packages</h1>
<p>Native means implemented in cubit. Via identifies the package performing the calculation.
NR means no dedicated workflow was identified in the reviewed sources. It does not establish absence.</p>
<p><a href="{repo}/blob/main/pkgdown/COMPARISON.md">Methods, sources and limitations</a> ·
<a href="{repo}/blob/main/pkgdown/comparison.csv">CSV table</a></p>
<div class="matrix" tabindex="0" role="region" aria-label="Feature matrix"><table>{matrix}</table></div></article>""")
add('Feature comparison','Compare four R packages across analytical workflows','comparison.html')
page('reference','Function reference',f"""<div class="wrap reading"><aside><b>By topic</b>{side}</aside><article>
<div class="eyebrow">R package · {len(signatures)} functions</div><h1>Function reference</h1>
<p>Choose a function to see arguments, return values, examples and related functions. <a href="comparison.html">Compare packages</a></p>
<input type="search" id="filter" aria-label="Filter functions" placeholder="Filter by function or keyword"><p id="count" role="status"></p>{ref}</article></div>""")
maps=[('circle','Circular','circular-reference','Inspect the two strands and gene-level GC3 values on a simulated mitochondrial genome.'),
('linear','Linear','linear-reference-and-sequence-tracks','Compare sequence windows with values matched to gene identifiers.'),
('compare','Comparative','compare-gene-order','Examine the order of annotated genes on two references with a shared scale.'),
('ideo','Ideogram','and-5-chromosome-level-views','Locate coding intervals along three synthetic chromosomes.'),
('wide','Genome-wide','and-5-chromosome-level-views','Compare feature scores at their midpoints with the overall median.')]
ids=[n.get('id') for n in H.parse(str(D/'genome-maps.html')).xpath('//h2')]
assert len(ids)==4
gallery=''
for i,(img,label,anchor,explain) in enumerate(maps):
    anchor=ids[min(i,3)]
    add(label+' map',explain,'gallery.html#'+img)
    gallery+=f'<section class="figure" id="{img}"><div><div class="eyebrow">Layout 0{i+1}</div><h2>{label}</h2><p>{explain}</p><a href="genome-maps.html#{anchor}">See the R code →</a></div><img src="{img}-1.png" alt="{label} genome plot"></section>'
page('gallery','Genome map gallery','<div class="wrap gallery"><div class="eyebrow">plotGenome()</div><h1>Genome map gallery</h1><p>Explore five layouts using simulated data. Select a plot to enlarge it.</p><div class="tabs">'+''.join(f'<a href="#{m[0]}">{m[1]}</a>' for m in maps)+'</div>'+gallery+'</div>')
cards=''.join(f'<a class="card" href="{key}.html"><span class="num">GUIDE &nbsp;0{i+1}</span><span class="arrow">↗</span><h3>{sections[i]}</h3><p>{desc[i]}</p></a>' for i,key in enumerate(keys))
page('index','Codon usage bias analysis in R',f"""<div class="wrap hero"><div class="lead">
<div class="eyebrow"><i></i> Integrative analysis and visualization</div>
<h1>Codon usage bias<br>analysis <em>in R</em></h1>
<p>Check coding sequences, compare codon usage across samples and visualize genomic patterns with cubit.</p>
<div class="actions"><a class="primary" href="getting-started.html">Get started &nbsp; →</a><a class="outline" href="#install">Install package</a></div></div>
<figure class="herofig"><img src="circle-1.png" alt="Circular genome map of simulated mitochondrial DNA with GC3 scores"><figcaption><a href="gallery.html#circle">Explore genome maps &nbsp; ↗</a></figcaption></figure></div>
<div class="band"><div class="wrap"><h2>Package guides</h2><div class="cards">{cards}</div></div></div>
<section class="wrap install" id="install"><div><div class="eyebrow">Installation</div><h2>Run cubit locally</h2><p>Install from <a href="{repo}">GitHub</a> using R 4.1 or newer. For local HTML guides, install Pandoc and use the command shown here.</p></div>
<div><pre><code>install.packages(c("remotes", "knitr", "rmarkdown"))
remotes::install_github(
  "ringku09/cubit", build_vignettes = TRUE,
  upgrade = "never"
)
library(cubit)
browseVignettes("cubit")</code></pre></div></section>
<section class="wrap install example"><div><div class="eyebrow">First analysis</div><h2>Read a codon table</h2><p>Use two short synthetic coding sequences to inspect alanine counts. See the <a href="reference.html#cubit">function reference</a> for input options.</p></div><div><pre><code>cds &lt;- c(first = "GCTGCCGCA", second = "GCGGCTGCC")
fit &lt;- cubit(cds)
fit$counts[, c("GCT", "GCC", "GCA", "GCG")]</code></pre></div></section>""")
add('Installation','Install cubit and open the guides','index.html#install')
(D/'app.js').write_text('const catalog = '+json.dumps(search)+';\n'+(P/'app.js').read_text())

# Validate site navigation, including links generated by the search dialog.
pages={p.name:H.parse(str(p)) for p in D.glob('*.html')}
for filename,doc in pages.items():
    ids=doc.xpath('//@id')
    assert len(ids)==len(set(ids)),filename
    for url in doc.xpath('//@href|//@src')+[item[2] for item in search]:
        if url.startswith('https://'):
            continue
        path,_,fragment=url.partition('#')
        target=path or filename
        assert (D/target).is_file(),url
        if fragment:
            assert fragment in pages[target].xpath('//@id'),url
print(f'Checked {len(pages)} pages and {len(search)} search results.')
