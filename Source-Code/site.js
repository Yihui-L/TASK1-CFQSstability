'use strict';
(() => {
 const one = s => document.querySelector(s);
 const many = s => Array.from(document.querySelectorAll(s));
 const dlg=one('#viewer'), image=one('#full-figure'), canvas=one('#viewer .canvas');
 const figures=many('.magnify');
 // A phone-sized fit can make the labels of a multi-panel SIESTA plot too small.
 const reading=document.createElement('button');
 reading.id='reading-size';
 reading.hidden=true;
 function readingSize(active){
   canvas.classList.remove('full');
   canvas.classList.toggle('readable',active);
   reading.textContent=active?'适屏':'放大';
   canvas.scrollTop=0;canvas.scrollLeft=0;
 }
 reading.onclick=()=>readingSize(!canvas.classList.contains('readable'));
 let n=0;
 function show(i) {
   n=(i+figures.length)%figures.length;
   const src=figures[n], caption=src.closest('figure').querySelector('figcaption span').textContent;
   one('#view-title').textContent=caption;
   image.src=one('#original').href=src.href;
   image.alt=src.querySelector('img').alt;
   const cut=/\/figures\/section_(\d+)\.png$/.exec(src.pathname);
   const width=cut?([410,510,680][Number(cut[1])]||850):850;
   reading.hidden=!src.pathname.includes('/figures/') || innerWidth*.96>=width;
   if(!reading.hidden&&!reading.isConnected)one('#original').before(reading);
   canvas.style.setProperty('--reading-width',width+'px');
   readingSize(!reading.hidden);
   if(!dlg.open)dlg.showModal();
 }
 function step(d){show(n+d)}
 if (figures.length && dlg.showModal){
   figures.forEach((f,i)=>f.addEventListener('click',e=>{
     if(e.metaKey||e.ctrlKey||e.shiftKey||e.altKey)return;
     e.preventDefault();show(i);
   }));
   if(figures.length<2){one('#forward').hidden=one('#back').hidden=true}
   dlg.addEventListener('keydown',e=>{
      if(canvas.classList.contains('full'))return;
      if (e.key==='ArrowRight')step(1);
      if (e.key==='ArrowLeft')step(-1);
   });
   one('#forward').onclick=()=>step(1);
   one('#back').onclick=()=>step(-1);
   one('#close').onclick=()=>dlg.close();
   dlg.onclick=e=>{if(e.target===dlg)dlg.close()};
   image.onclick=e=>{
     const r=image.getBoundingClientRect(), x=(e.clientX-r.x)/r.width, y=(e.clientY-r.y)/r.height;
     if(canvas.classList.toggle('full')){
       canvas.scrollLeft=x*image.offsetWidth-canvas.clientWidth/2;
       canvas.scrollTop=y*image.offsetHeight-canvas.clientHeight/2;
     }
   };
 }
 const btns=many('[data-beta]');
 btns.forEach(btn=>btn.addEventListener('click',()=>{
    btns.forEach(b=>b.setAttribute('aria-pressed',String(btn===b)));
    const fig=one('#spotlight');
    fig.querySelector('img').src=btn.dataset.image;
    fig.querySelector('img').alt=btn.dataset.beta+' 的两处磁面截面';
    fig.querySelectorAll('a').forEach(a=>a.href=btn.dataset.image);
    one('#spotlight-caption').textContent='磁面截面 · ⟨β⟩ = '+btn.dataset.beta;
    one('#spotlight-values').textContent=btn.dataset.reading;
 }));
 const query=one('#q');
 if(query){
   const parts=s=>s.toLowerCase().trim().split(/\s+/).filter(Boolean);
   const list=one('#book-matches');
   const elem=(tag,txt)=>{let o=document.createElement(tag);o.textContent=txt;return o};
   function search(){
      const words=parts(query.value);
      list.replaceChildren();
      if(!words.length){one('#book-count').textContent='请输入检索词。';return}
      let count=0;
      for(const [path,label,body] of window.CFQS_INDEX){
        const corpus=(label+' '+body).toLowerCase();
        if(!words.every(w=>corpus.includes(w))) continue;
        const pos=Math.max(0,body.toLowerCase().indexOf(words[0])-32);
        const txt=(pos?'…':'')+body.slice(pos,pos+156)+(body.length>pos+156?'…':'');
        const li=elem('li',''), a=elem('a',label), p=elem('p','');
        a.href='../'+path;
        const k=txt.toLowerCase().indexOf(words[0]);
        if(k>=0)p.append(txt.slice(0,k),elem('mark',txt.slice(k,k+words[0].length)),txt.slice(k+words[0].length));else p.textContent=txt;
        li.append(a,p);list.append(li);count++;
      }
      one('#book-count').textContent=count?'找到 '+count+' 个相关小节。':'无匹配小节，请缩短关键词。';
   }
   query.value=new URLSearchParams(location.search).get('q')||'';
   query.addEventListener('input',search);search();
   if(query.value)one('.book-find input').value=query.value;
 }
})();
