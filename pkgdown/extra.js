document.addEventListener("DOMContentLoaded",()=>{
 const q=document.getElementById("ds-search");
 if(!q)return;
 const list=document.getElementById("ds-links");
 const links=Array.from(document.querySelectorAll("main h2")).map((h,i)=>{
   const a=document.createElement("a");
   if(!h.id)h.id="question-"+i;
   a.href="#"+h.id;
   a.textContent=h.textContent.trim();
   list.appendChild(a);
   return a;
 });
 function filter(){
   const query=q.value.trim().toLowerCase();
   links.forEach(a=>a.hidden=!a.textContent.toLowerCase().includes(query));
   const n=links.filter(a=>!a.hidden).length;
   document.getElementById("ds-count").textContent=n===0?"No matches. Try model or precision.":n+" matching "+(n===1?"question":"questions");
 }
 q.addEventListener("input",filter);
 q.addEventListener("keydown",e=>{if(e.key==="Enter"){const a=links.find(a=>!a.hidden);if(a)a.click();}});
 filter();
 const range=document.getElementById("ds-var");
 function update(){
   const v=Number(range.value)/10;
   const avg=Math.exp(v/2);
   document.getElementById("ds-read").textContent="Variance "+v.toFixed(1)+" · Population mean "+avg.toFixed(3);
   document.getElementById("ds-pop").style.width=(100*avg/Math.E)+"%";
 }
 range.addEventListener("input",update);update();
});