document.addEventListener("DOMContentLoaded",()=>{
 const controls=document.querySelectorAll(".ds-choice button");
 const values={RMSE:[0.48461248596,3.05614984331],MAE:[1.27400023748,0.97677952259]};
 controls.forEach(button=>button.addEventListener("click",()=>{
   const key=button.dataset.score;
   controls.forEach(b=>b.setAttribute("aria-pressed",String(b===button)));
   document.getElementById("ds-unit").textContent="Reduction in "+key+" vs. a straight line (g)";
   document.querySelectorAll(".ds-bar").forEach((row,i)=>{
     row.querySelector("b").textContent=values[key][i].toFixed(2);
     row.querySelector("i").style.width=(values[key][i]/3.5*100)+"%";
   });
 }));
 if(/\/articles\/(index\.html)?$/.test(location.pathname)){
   const main=document.querySelector("main");
   const entries=Array.from(main.querySelectorAll("a[href]")).filter(a=>/\.html$/.test(a.getAttribute("href"))&&a.textContent.trim());
   const panel=document.createElement("div");
   panel.className="ds-filter";
   panel.innerHTML='<label for="guide-search">Find a guide by title or topic</label><input id="guide-search" type="search" placeholder="Try prediction or missing"><output aria-live="polite"></output>';
   const input=panel.querySelector("input");
   const titles=new Set(["Start here","End-to-end workflows","Distributions and model checks","Prediction and validation","Repeated measurements and study design","Missing data and event times","Inference and simulation evidence"]);
   const headings=Array.from(main.querySelectorAll("*")).filter(el=>
     titles.has(el.textContent.trim()) && !Array.from(el.children).some(c=>titles.has(c.textContent.trim())));
   headings.forEach(h=>h.classList.add("ds-guide-topic"));
   const groups=headings.map(h=>({h,links:[]}));
   for(const a of entries){
     const group=groups.filter(g=>g.h.compareDocumentPosition(a)&4).pop();
     if(group) group.links.push(a);
   }
   main.querySelector("h1").parentElement.after(panel);
   function searchGuides(){
     const q=input.value.toLowerCase().trim();
     let count=0;
     for(const g of groups){
       if(!g.links.length)continue;
       let found=0;
       for(const a of g.links){
         const show=(a.textContent+" "+g.h.textContent).toLowerCase().includes(q);
         const item=a.closest("li");
         (item && item.querySelectorAll("a").length===1 ? item : a).hidden=!show;
         if(show)found++;
       }
       g.h.hidden=!found;
       count+=found;
     }
     panel.querySelector("output").textContent=count?count+(count===1?" matching guide":" matching guides"):"No matches. Try another topic.";
   }
   input.addEventListener("input",searchGuides);
   searchGuides();
 }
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
document.addEventListener("DOMContentLoaded",()=>{
 const input=document.getElementById("limit27");
 if(!input)return;
 function render(){
   const v=Number(input.value);
   let count=0;
   const rows=document.querySelectorAll(".test27");
   rows.forEach(el=>{
     const low=Number(el.dataset.low), high=Number(el.dataset.high);
     const state=low>v?"Above margin":high<=v?"Inside margin":"Uncertain";
     el.querySelector("em").textContent=state;
     el.querySelector("b").style.left=(100*v/15)+"%";
     if(low>v)count++;
   });
   document.getElementById("out27").textContent=v.toFixed(1)+" ms/day · "+count+" of "+rows.length+" intervals above margin";
 }
 input.addEventListener("input",render);
 render();
});

document.addEventListener("DOMContentLoaded", function () {
  const unit = document.getElementById("unit28");
  if (!unit) return;
  const refresh = () => document.querySelectorAll(".cf28 .band28").forEach((el,i) => {
    el.hidden = i !== unit.selectedIndex;
  });
  unit.addEventListener("change",refresh);
  refresh();
});
document.addEventListener("DOMContentLoaded", function () {
  const menu = document.getElementById("metric29");
  if (!menu) return;
  const draw = () => document.querySelectorAll("#bars29 [data-rates]").forEach(row => {
    const v = Number(row.dataset.rates.split(",")[menu.selectedIndex]);
    row.querySelector("b").textContent = v.toFixed(2) + "%";
    row.querySelector("progress").value = v;
  });
  menu.addEventListener("change",draw);
  draw();
});

document.addEventListener("DOMContentLoaded", function () {
  const menu = document.getElementById("cost30");
  if (!menu) return;
  const draw = () => {
    let best = Infinity, label = "";
    document.querySelectorAll("#bars30 [data-cost]").forEach(row => {
      const v = Number(row.dataset.cost.split(",")[menu.selectedIndex]);
      row.querySelector("b").textContent = v.toFixed(3);
      row.querySelector("progress").value = v;
      if (v < best) { best = v; label = row.querySelector("span").textContent; }
    });
    document.getElementById("best30").textContent = label + " has the lowest mean cost at " + best.toFixed(3) + ".";
  };
  menu.addEventListener("change",draw);
  draw();
});

function dsmaAssignmentGraph() {
  const menu = document.getElementById("ds-person");
  if (!menu || menu.options.length > 1) return;
  for (let i=1;i<=8;i++) menu.add(new Option("P"+i,i));
  function draw() {
    const p=Number(menu.value);
    const y=i=>22+36*(i-1);
    let links="",labels="";
    for (let i=1;i<=8;i++) {
      for (let k=0;k<3;k++) {
        const j=1+(i-1+k)%8;
        const active=!p || p===i;
        links+='<line x1="52" x2="348" y1="'+y(i)+'" y2="'+y(j)+'" stroke="'+
          (active?"#00867c":"#b9ccce")+'" stroke-width="'+(active?2.7:1)+'"/>';
      }
      labels+='<text x="12" y="'+(y(i)+5)+'">P'+i+'</text><text x="358" y="'+(y(i)+5)+'">A'+i+'</text>';
    }
    const desc=p?"P"+p+" sees "+[0,1,2].map(k=>"A"+(1+(p-1+k)%8)).join(", "):"Eight people, eight advertisements and 24 planned observations.";
    document.getElementById("ds-edges").innerHTML='<svg viewBox="0 0 400 296" role="img" aria-label="'+desc+'">'+links+'<g fill="currentColor">'+labels+'</g></svg>';
    document.getElementById("ds-pairs").textContent=desc;
  }
  menu.addEventListener("change",draw);
  draw();
}
if (document.readyState==="loading") document.addEventListener("DOMContentLoaded",dsmaAssignmentGraph);
else dsmaAssignmentGraph();
