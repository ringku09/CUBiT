const one=s=>document.querySelector(s), all=s=>Array.from(document.querySelectorAll(s));
const search=one('#finder'), query=one('#query'), matches=one('#matches');
function results(){
  const q=query.value.toLowerCase().trim();
  matches.replaceChildren();
  const hits=catalog.filter(([t,d])=>(t+' '+d).toLowerCase().includes(q));
  hits.sort((a,b)=>Number(b[0].toLowerCase().startsWith(q))-Number(a[0].toLowerCase().startsWith(q)));
  for(const [t,d,url] of hits){
    const a=document.createElement('a'),b=document.createElement('b'),s=document.createElement('span');
    a.href=url;b.textContent=t;s.textContent=d;a.append(b,s);matches.append(a);
    a.onclick=()=>{search.close();if(one('#filter')){one('#filter').value='';applyFilter()}};
  }
  if(!hits.length)matches.textContent='No matches. Try GC3, PCA or plotGenome.';
}
one('.search').onclick=()=>{query.value='';results();search.showModal();query.focus()};
query.oninput=results;
one('#close').onclick=()=>search.close();
document.addEventListener('keydown',e=>{
  if(e.key==='/'&&!one('dialog[open]')&&!e.target.matches('input,textarea')){e.preventDefault();one('.search').click()}
  if(e.key==='Enter'&&e.target===query){e.preventDefault();matches.querySelector('a')?.click()}
});
for(const d of all('dialog'))d.onclick=e=>{if(e.target===d)d.close()};
for(const pre of all('pre')){
  const code=pre.querySelector('code'); if(!code)continue;
  const btn=document.createElement('button');btn.className='copy';btn.textContent='Copy';
  btn.onclick=async()=>{
    const value=code.textContent.split('\n').filter(l=>!l.trim().startsWith('#>')).join('\n').trim();
    try{await navigator.clipboard.writeText(value);btn.textContent='Copied'}
    catch{const r=document.createRange();r.selectNodeContents(code);getSelection().removeAllRanges();getSelection().addRange(r);btn.textContent='Selected'}
    setTimeout(()=>btn.textContent='Copy',1800)
  };
  pre.append(btn);
}
const view=one('#viewer');one('#viewer button').onclick=()=>view.close();
for(const img of all('main img')){
  img.tabIndex=0;img.setAttribute('role','button');img.setAttribute('aria-label','Enlarge '+img.alt);
  img.onclick=()=>{one('#viewer img').src=img.src;one('#viewer img').alt=img.alt;view.showModal()};
  img.onkeydown=e=>{if(['Enter',' '].includes(e.key)){e.preventDefault();img.click()}};
}
function applyFilter(){
  const term=one('#filter').value.trim().toLowerCase();
  let count=0;
  for(const d of all('details')){d.hidden=!d.querySelector('summary').textContent.toLowerCase().includes(term);if(!d.hidden)count++}
  for(const g of all('.group'))g.hidden=!g.querySelector('details:not([hidden])');
  one('#count').textContent=count===0?'No matching functions. Clear the filter to show all.':count+' of '+all('details').length+' functions';
}
if(one('#filter')){
  one('#filter').oninput=applyFilter;applyFilter();
  const jump=()=>{const target=document.getElementById(location.hash.slice(1));if(!target)return;
    one('#filter').value='';applyFilter();if(target.tagName==='DETAILS')target.open=true;target.scrollIntoView()};
  window.addEventListener('hashchange',jump);jump();
  for(const a of all('aside a'))a.addEventListener('click',()=>{one('#filter').value='';applyFilter()});
}
