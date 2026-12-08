// JavaScript is deliberately a renderer/controller: the WASM library owns
// evaluation, fitting, spline construction, offset geometry and projection.
const $ = (id) => document.getElementById(id);
const radians = (degrees) => degrees * Math.PI / 180;
const pretty = (n, digits = 3) => Number.isFinite(n) ? String(Number(n.toFixed(digits))) : "—";
const num = (n) => Number(n).toFixed(3).replace(/0+$/, "").replace(/\.$/, "");
const color = ["#4ce0cb", "#84b5ff", "#4ce0cb", "#84b5ff"];
const defaults = {
  explore: {k0: -0.35, rate: 0.17, length: 6, theta: 10, fraction: 0.55, offset: 0.5},
  hermite: {points: [[0, 0], [5, 1.2]], theta0: 10, theta1: 70, fraction: 0.5},
  spline: {points: [[0,0], [1.2,0.65], [2.6,1.8], [4.1,0.3], [5.5,0.8]], boundary: 0, theta0: 20, theta1: -10, fraction: 0.52},
  projection: {k0: -0.25, rate: 0.15, length: 6, theta: 10, points: [[2.8,1.4]]}
};
const config = {
  explore: {
    title: "Euler spiral", kicker: "01 / CURVATURE",
    description: "A clothoid is a curve whose curvature changes at a constant rate. Try a negative initial curvature and a positive rate.",
    hint: "<strong>Try this:</strong> set κ′ to zero for a circular arc. Set both κ₀ and κ′ to zero for a straight line.",
    subtitle: "Base curve, ISO offset and sampled tangent",
    learnTitle: "What does curvature mean?",
    learn: "Curvature tells you how sharply a curve turns. Positive curvature turns left, negative curvature turns right, and zero curvature is straight. A clothoid changes curvature linearly with distance; that's why it connects straight and circular sections so smoothly. The orange dashed line is a parallel ISO offset, sampled at the same base arc lengths.",
    guide: "numerics.md", legend: [["Clothoid","#4ce0cb"],["ISO offset","#ff9560"],["Sample","#eaf5f1"]]
  },
  hermite: {
    title: "Endpoint fitting", kicker: "02 / G¹ INTERPOLATION",
    description: "Drag the two orange endpoints and choose their tangent directions. Rust fits a single clothoid that matches both positions and headings.",
    hint: "<strong>Try this:</strong> point the two headings in different directions. G¹ continuity means the tangent agrees, without requiring matching curvature.",
    subtitle: "Single clothoid through two prescribed poses",
    learnTitle: "Smooth directions, not just positions.",
    learn: "G¹ Hermite interpolation fits the curve between two poses: a position and a tangent direction at each endpoint. The generalized Fresnel integrals are solved for length, initial curvature and curvature rate. Difficult endpoint configurations may not have a suitable branch; the solver reports that as an error instead of drawing an invented curve.",
    guide: "interpolation.md", legend: [["Fitted clothoid","#4ce0cb"],["Endpoint tangents","#ff9560"],["Sample","#eaf5f1"]]
  },
  spline: {
    title: "Smooth spline", kicker: "03 / G² INTERPOLATION",
    description: "Drag the five waypoints. Individual clothoids join with matching position, tangent and curvature. Choose open or closed boundary conditions. The periodic mode has its own loop preset.",
    hint: "<strong>Try this:</strong> move an interior point up or down. Watch the curvature graph remain continuous across the colored segments.",
    subtitle: "G² clothoid pieces and waypoint positions",
    learnTitle: "Continuous curvature at every join.",
    learn: "A G² spline connects multiple waypoints without sudden changes in curvature. Natural boundaries make both endpoint curvatures zero; clamped boundaries fix their headings. Periodic boundaries create a closed loop with matching curvature and tangent at the seam. Segment colors make the separate clothoid pieces visible.",
    guide: "splines.md", legend: [["Clothoid pieces","#4ce0cb"],["Adjacent piece","#84b5ff"],["Waypoints","#ff9560"]]
  },
  projection: {
    title: "Closest point", kicker: "04 / GEOMETRIC QUERY",
    description: "Drag the orange query point or click anywhere on the plot. The Rust library computes the closest location on the finite curve.",
    hint: "<strong>Try this:</strong> move the point beyond an endpoint. The minimum can be at the boundary instead of at a perpendicular projection.",
    subtitle: "Closest point, Euclidean distance and signed lateral coordinate",
    learnTitle: "Distance to a curved line.",
    learn: "Projection minimizes the Euclidean distance between the query point and every location on the finite path. When the nearest location is interior, the line to the query is perpendicular to the tangent. At endpoints the lateral coordinate is still the normal component, and need not equal the full distance.",
    guide: "geometry.md", legend: [["Clothoid","#4ce0cb"],["Query point","#ff9560"],["Nearest point","#eaf5f1"]]
  }
};
let states = structuredClone(defaults);
let mode = "explore";
let engine = null;
let frame = 0;
let mapping = null;
let drag = null;
const svg = $("plot");
const controls = $("controls");
const textDecoder = new TextDecoder();

function slider(key, label, min, max, step, help, unit="") {
  const value = states[mode][key];
  return '<div class="control"><label class="control-line" for="ctl-'+key+'">'+label+
    '<output class="control-value" id="value-'+key+'">'+pretty(value, 2)+unit+'</output></label>'+
    '<p class="control-help">'+help+'</p><input type="range" id="ctl-'+key+'" data-key="'+key+'" min="'+min+'" max="'+max+'" step="'+step+'" value="'+value+'" data-unit="'+unit+'"></div>';
}
function coords(points, labels) {
  return '<div class="control"><div class="control-line">Coordinates <span class="control-help">drag or type</span></div>'+
    '<div class="coordinate-grid"><span></span><span class="coord-title">x</span><span class="coord-title">y</span>'+
    points.map((p,i)=>'<span>'+labels[i]+'</span>'+
      p.map((v,j)=>'<input aria-label="'+labels[i]+' '+(j===0?'x':'y')+'" type="number" step="0.1" min="-15" max="15" data-point="'+i+'" data-axis="'+j+'" value="'+Number(v.toFixed(2))+'">').join("")).join("")+
    '</div></div>';
}
function renderControls() {
  const s=states[mode], c=config[mode];
  $("example-title").textContent=c.title;
  $("example-kicker").textContent=c.kicker;
  $("example-description").textContent=c.description;
  $("hint").innerHTML=c.hint;
  $("plot-subtitle").textContent=c.subtitle;
  $("legend").innerHTML=c.legend.map(([title,clr])=>'<span><i style="background:'+clr+'"></i>'+title+'</span>').join("");
  $("learn-title").textContent=c.learnTitle;
  $("learn-body").textContent=c.learn;
  $("guide-link").href="https://github.com/AlexandreBinninger/clothoid-rust/blob/main/docs/"+c.guide;
  let html="";
  if(mode==="explore" || mode==="projection") {
    html+=slider("k0","Initial curvature κ₀",-1.5,1.5,0.01,"Turning rate at the start");
    html+=slider("rate","Curvature rate κ′",-0.8,0.8,0.01,"How quickly the turn changes");
    html+=slider("length","Arc length L",0.5,10,0.1,"Total distance along the curve");
    html+=slider("theta","Starting heading",-180,180,1,"Rotate the starting tangent","°");
  }
  if(mode==="explore") {
    html+=slider("offset","ISO offset",-1.5,1.5,0.05,"Positive = left of the tangent");
    html+=slider("fraction","Sample location",0,1,0.01,"Move along arc length");
  }
  if(mode==="hermite") {
    html+=coords(s.points,["P₀","P₁"]);
    html+=slider("theta0","Start heading",-180,180,1,"Tangent at P₀","°");
    html+=slider("theta1","End heading",-180,180,1,"Tangent at P₁","°");
    html+=slider("fraction","Sample location",0,1,0.01,"Move along arc length");
  }
  if(mode==="spline") {
    html+='<div class="control"><label for="boundary" class="control-line">Boundary conditions</label><select id="boundary"><option value="0">Natural · zero endpoint κ</option><option value="1">Clamped · fixed headings</option><option value="2">Periodic · closed loop</option></select></div>';
    html+=coords(s.points,s.points.map((_,i)=>"P"+i));
    if(s.boundary===1) {
      html+=slider("theta0","Start heading",-180,180,1,"Prescribed start tangent","°");
      html+=slider("theta1","End heading",-180,180,1,"Prescribed end tangent","°");
    }
    html+=slider("fraction","Sample location",0,1,0.01,"Move along arc length");
  }
  if(mode==="projection") html+=coords(s.points,["Q"]);
  controls.innerHTML=html;
  if(mode==="spline") {
    const select=$("boundary"); select.value=String(s.boundary);
    select.addEventListener("change",()=>{
      const value=Number(select.value);
      if(s.boundary!==2 && value===2) {
        s.openPoints=structuredClone(s.points);
        s.points=structuredClone(s.closedPoints||[[0,0],[2,-1],[4,0],[3.8,2],[1.2,2.4]]);
      } else if(s.boundary===2 && value!==2) {
        s.closedPoints=structuredClone(s.points);
        s.points=structuredClone(s.openPoints||defaults.spline.points);
      }
      s.boundary=value;
      renderControls(); schedule();
      $("boundary").focus();
    });
  }
  controls.querySelectorAll("[data-key]").forEach(input=>input.addEventListener("input",()=>{
    s[input.dataset.key]=Number(input.value);
    $("value-"+input.dataset.key).textContent=pretty(Number(input.value),2)+input.dataset.unit;
    schedule();
  }));
  controls.querySelectorAll("[data-point]").forEach(input=>input.addEventListener("change",()=>{
    const value=Number(input.value);
    if(input.value.trim()!=="" && Number.isFinite(value)) {
      s.points[Number(input.dataset.point)][Number(input.dataset.axis)]=Math.max(-15,Math.min(15,value));
    }
    input.value=Number(s.points[Number(input.dataset.point)][Number(input.dataset.axis)].toFixed(2));
    schedule();
  }));
}

function switchMode(next) {
  mode=next; drag=null; mapping=null;
  document.querySelectorAll(".tab").forEach(t=>{
    const active=t.dataset.mode===mode;
    t.classList.toggle("active",active); t.setAttribute("aria-selected",String(active));
    t.tabIndex=active?0:-1;
  });
  renderControls(); schedule();
}
const tabs=[...document.querySelectorAll(".tab")];
tabs.forEach((tab,i)=>{
  tab.addEventListener("click",()=>switchMode(tab.dataset.mode));
  tab.addEventListener("keydown",event=>{
    if(!["ArrowLeft","ArrowRight","Home","End"].includes(event.key)) return;
    event.preventDefault();
    const index=event.key==="Home"?0:event.key==="End"?tabs.length-1:(i+(event.key==="ArrowRight"?1:-1)+tabs.length)%tabs.length;
    switchMode(tabs[index].dataset.mode); tabs[index].focus();
  });
});
$("reset").addEventListener("click",()=>{
  states[mode]=structuredClone(defaults[mode]); drag=null; mapping=null; renderControls(); schedule();
});
function schedule() {
  if(!frame) frame=requestAnimationFrame(()=>{frame=0;render();});
}
function calculate() {
  const s=states[mode], e=engine;
  let status;
  if(mode==="explore") status=e.explore(s.k0,s.rate,s.length,radians(s.theta),s.fraction,s.offset);
  else if(mode==="hermite") status=e.hermite(...s.points[0],radians(s.theta0),...s.points[1],radians(s.theta1),s.fraction);
  else if(mode==="spline") {
    e.reset_waypoints();
    for(const point of s.points) if(e.add_waypoint(...point)!==0) throw new Error("Invalid waypoint");
    status=e.spline(s.boundary,radians(s.theta0),radians(s.theta1),s.fraction);
  } else status=e.projection(s.k0,s.rate,s.length,radians(s.theta),...s.points[0]);
  if(status!==0) throw new Error(textDecoder.decode(new Uint8Array(e.memory.buffer,e.error_ptr(),e.error_len())));
  const v=new Float64Array(e.memory.buffer,e.packet_ptr(),e.packet_len()).slice();
  if(v[0]!==1 || v.length!==12+5*v[1]+3*v[2] || !v.every(Number.isFinite)) throw new Error("The numerical data could not be displayed.");
  const samples=[], offsets=[];
  let i=12;
  for(let n=0;n<v[1];n++,i+=5) samples.push({s:v[i],x:v[i+1],y:v[i+2],k:v[i+3],segment:v[i+4]});
  for(let n=0;n<v[2];n++,i+=3) offsets.push({s:v[i],x:v[i+1],y:v[i+2]});
  return {samples,offsets,length:v[3],selected:{s:v[4],x:v[5],y:v[6],theta:v[7],k:v[8]},distance:v[9],lateral:v[10],segments:v[11]};
}
function mapFor(data) {
  const coords=[...(data?.samples||[]),...(data?.offsets||[]),...(states[mode].points||[]).map(([x,y])=>({x,y}))];
  if(!coords.length) coords.push({x:0,y:0},{x:5,y:2});
  const xs=coords.map(p=>p.x),ys=coords.map(p=>p.y);
  const loX=Math.min(...xs),hiX=Math.max(...xs),loY=Math.min(...ys),hiY=Math.max(...ys);
  const w=Math.max(2.5,(hiX-loX)*1.28),h=Math.max(2,(hiY-loY)*1.4);
  const scale=Math.min(740/w,368/h);
  const cx=(loX+hiX)/2,cy=(loY+hiY)/2;
  return {scale,cx,cy,x:p=>410+(p.x-cx)*scale,y:p=>225-(p.y-cy)*scale,
    inverse:(x,y)=>[cx+(x-410)/scale,cy-(y-225)/scale]};
}
const xy=(m,p)=>num(m.x(p))+","+num(m.y(p));
function line(x1,y1,x2,y2,stroke,width=1,extra="") {
  return '<line x1="'+num(x1)+'" y1="'+num(y1)+'" x2="'+num(x2)+'" y2="'+num(y2)+'" stroke="'+stroke+'" stroke-width="'+width+'" stroke-linecap="round" '+extra+'/>';
}
function label(x,y,value,extra="") {
  return '<text x="'+num(x)+'" y="'+num(y)+'" class="tick" '+extra+'>'+value+'</text>';
}
function circle(x,y,r,fill,extra="") {
  return '<circle cx="'+num(x)+'" cy="'+num(y)+'" r="'+r+'" fill="'+fill+'" '+extra+'/>';
}
function niceStep(value) {
  const exponent=Math.pow(10,Math.floor(Math.log10(value)));
  return [1,2,5,10].map(v=>v*exponent).find(v=>v>=value);
}
function grid(m) {
  let out="";
  const [x0,y1]=m.inverse(0,0),[x1,y0]=m.inverse(820,450);
  const step=niceStep(76/m.scale);
  for(let x=Math.ceil(x0/step)*step,n=0;x<=x1 && n<80;x+=step,n++) {
    const v=m.x({x}),axis=Math.abs(x)<=step*1e-9;
    out+=line(v,0,v,450,axis?"#47666b":"#27444a",axis?1.4:1);
    if(v>20&&v<800) out+=label(v,438,pretty(x,2),'text-anchor="middle"');
  }
  for(let y=Math.ceil(y0/step)*step,n=0;y<=y1&&n<80;y+=step,n++){
    const v=m.y({y}),axis=Math.abs(y)<=step*1e-9;
    out+=line(0,v,820,v,axis?"#47666b":"#27444a",axis?1.4:1);
    if(v>18&&v<428) out+=label(8,v-5,pretty(y,2));
  }
  return out+label(800,430,"x",'text-anchor="end"')+label(17,17,"y");
}
function paths(samples,m,offset=false) {
  let html="";
  const groups=[];
  for(const p of samples) {
    if(!groups.length || (!offset && groups.at(-1)[0].segment!==p.segment)) groups.push([]);
    groups.at(-1).push(p);
  }
  for(const arr of groups) {
    const d=arr.map((p,i)=>(i?"L":"M")+xy(m,p)).join(" ");
    html+='<path class="curve-path" d="'+d+'" stroke="'+(offset?"#ff9560":color[(arr[0].segment||0)%color.length])+'" '+(offset?'stroke-dasharray="7 6" stroke-width="2.6" opacity=".9"':"")+'/>';
  }
  return html;
}
function arrow(m,p,theta,clr,dist=46,name="") {
  const x=m.x(p),y=m.y(p),dx=Math.cos(theta)*dist,dy=-Math.sin(theta)*dist;
  const ex=x+dx,ey=y+dy,angle=Math.atan2(dy,dx),a=8;
  let out=line(x,y,ex,ey,clr,2.4);
  out+=line(ex,ey,ex-a*Math.cos(angle-.5),ey-a*Math.sin(angle-.5),clr,2.4);
  out+=line(ex,ey,ex-a*Math.cos(angle+.5),ey-a*Math.sin(angle+.5),clr,2.4);
  if(name) out+=label(ex+7,ey-6,name,'fill="'+clr+'"');
  return out;
}
function marker(m,p,name,index) {
  const x=m.x(p),y=m.y(p);
  return '<g class="drag-node" data-node="'+index+'" aria-label="Drag '+name+'">'+
    circle(x,y,17,"transparent",'style="fill:transparent;stroke:none"')+circle(x,y,7,"#ff9560")+
    '<text x="'+num(x+10)+'" y="'+num(y-12)+'" class="node-label">'+name+'</text></g>';
}
function drawCurve(data) {
  const m=drag?.map||mapFor(data); mapping=m;
  let out=grid(m);
  if(data) {
    if(data.offsets.length && Math.abs(states[mode].offset)>1e-12) out+=paths(data.offsets,m,true);
    out+=paths(data.samples,m);
    if(mode==="projection") {
      const q={x:states[mode].points[0][0],y:states[mode].points[0][1]};
      out+=line(m.x(q),m.y(q),m.x(data.selected),m.y(data.selected),"#ff9560",2,'stroke-dasharray="5 5"');
    }
    const start=data.samples[0],end=data.samples.at(-1);
    if(!states[mode].points || mode==="projection") {
      out+=circle(m.x(start),m.y(start),4,"#eaf5f1");
      out+=circle(m.x(end),m.y(end),4,"#eaf5f1");
    }
    const sel=data.selected;
    out+=arrow(m,sel,sel.theta,"#eaf5f1",43,"T");
    if(mode==="explore" || mode==="projection") out+=arrow(m,sel,sel.theta+Math.PI/2,"#aac5c5",29,"N");
    out+=circle(m.x(sel),m.y(sel),6,"#4ce0cb",'class="selection"');
  }
  const s=states[mode];
  if(s.points) s.points.forEach(([x,y],i)=>{
    const p={x,y};
    if(mode==="hermite") out+=arrow(m,p,radians(i===0?s.theta0:s.theta1),"#ff9560",50);
    out+=marker(m,p,mode==="projection"?"Q":"P"+i,i);
  });
  svg.innerHTML=out;
}
function drawCurvature(data) {
  const graph=$("curvature");
  if(!data) {graph.innerHTML=label(550,110,"Curve data unavailable",'text-anchor="middle"');return;}
  const ks=data.samples.map(p=>p.k);
  let lo=Math.min(0,...ks),hi=Math.max(0,...ks);
  const pad=Math.max((hi-lo)*.14,.025);
  lo-=pad;hi+=pad;
  const x=p=>52+1010*p.s/data.length,y=p=>178-146*(p.k-lo)/(hi-lo);
  let out="";
  const zero=y({k:0});
  out+=line(52,zero,1062,zero,"#69858a",1,'stroke-dasharray="4 5"');
  out+=label(38,zero+4,"0",'text-anchor="end"');
  out+=label(38,35,pretty(hi,2),'text-anchor="end"');
  out+=label(38,182,pretty(lo,2),'text-anchor="end"');
  for(let i=0;i<=4;i++){
    const v=52+i*1010/4;
    out+=line(v,30,v,181,"#2b4950",1,'stroke-dasharray="2 5"');
    out+=label(v,199,pretty(data.length*i/4,2),'text-anchor="middle"');
  }
  out+=paths(data.samples.map(p=>({...p,x:p.s,y:p.k})),{x:p=>x(p),y:p=>y(p)});
  const sel=data.selected;
  out+=line(x(sel),26,x(sel),185,"#d2e9e2",1.2,'stroke-dasharray="4 4"');
  out+=circle(x(sel),y(sel),5.5,"#eaf5f1",'stroke="#102830" stroke-width="2"');
  out+=label(550,216,"arc length s",'text-anchor="middle"');
  out+=label(12,17,"κ");
  graph.innerHTML=out;
}
function updateMetrics(data) {
  const s=data?.selected;
  const metrics = mode==="projection" ? [
    ["Nearest s",s?.s,""],["Distance",data?.distance,""],["Lateral",data?.lateral,""],["Curvature",s?.k,""]
  ] : [["Length L",data?.length,""],["Arc length s",s?.s,""],["Curvature κ",s?.k,""],["Heading",s?.theta*180/Math.PI,"°"]];
  $("metrics").innerHTML=metrics.map(([name,v,unit])=>'<div class="metric"><div class="metric-label">'+name+'</div><div class="metric-value">'+pretty(v,3)+'<small>'+unit+'</small></div></div>').join("");
}
function f64(value) {
  const v=Number(value.toFixed(4));
  return Number.isInteger(v) ? v.toFixed(1) : String(v);
}
function snippet() {
  const s=states[mode],r=f64;
  const angle=t=>r(t)+"_f64.to_radians()";
  const pose=(p,t)=>"Pose::new("+r(p[0])+", "+r(p[1])+", "+angle(t)+")";
  if(mode==="explore" || mode==="projection") {
    let code="use clothoid::{Clothoid, Point, Pose};\n\nlet c = Clothoid::new(\n    "+pose([0,0],s.theta)+",\n    "+r(s.k0)+", "+r(s.rate)+", "+r(s.length)+",\n)?;\n";
    if(mode==="explore") code+="let s = c.length() * "+r(s.fraction)+";\nlet state = c.sample(s)?;\nlet offset = c.offset_position_at(s, "+r(s.offset)+")?;";
    else code+="let q = Point::new("+s.points[0].map(r).join(", ")+");\nlet hit = c.project(q)?;";
    return code;
  }
  if(mode==="hermite") return "use clothoid::{Clothoid, Pose};\n\nlet c = Clothoid::fit_g1(\n    "+pose(s.points[0],s.theta0)+",\n    "+pose(s.points[1],s.theta1)+",\n)?;\nlet state = c.sample(c.length() * "+r(s.fraction)+")?;";
  const points=s.points.map(p=>"    Point::new("+p.map(r).join(", ")+"),").join("\n");
  const fit=s.boundary===0?"interpolate(&points)":s.boundary===2?"interpolate_periodic(&points)":"interpolate_clamped(&points, "+angle(s.theta0)+", "+angle(s.theta1)+")";
  return "use clothoid::{ClothoidSpline, Point};\n\nlet points = [\n"+points+"\n];\nlet spline = ClothoidSpline::"+fit+"?;";
}
function render() {
  $("snippet").textContent=snippet();
  if(!engine) {drawCurve(null); drawCurvature(null); updateMetrics(null); return;}
  let data=null;
  try {
    data=calculate();
    $("message").classList.remove("visible");
  } catch(error) {
    $("message").textContent="Solver: "+error.message+". Try moving a point or adjusting the angle.";
    $("message").classList.add("visible");
  }
  drawCurve(data);drawCurvature(data);updateMetrics(data);
}
function pointer(event) {
  const p=svg.createSVGPoint();
  p.x=event.clientX;p.y=event.clientY;
  const ctm=svg.getScreenCTM();
  return ctm?p.matrixTransform(ctm.inverse()):null;
}
svg.addEventListener("pointerdown",event=>{
  const node=event.target.closest("[data-node]");
  if(!mapping || event.button!==0) return;
  if(!node && mode!=="projection") return;
  event.preventDefault();
  drag={index:node?Number(node.dataset.node):0,map:mapping,id:event.pointerId};
  if(!node) moveDrag(event);
  try { svg.setPointerCapture(event.pointerId); } catch { /* document listeners still work */ }
});
function moveDrag(event) {
  if(!drag || event.pointerId!==drag.id) return;
  const p=pointer(event);
  if(!p) return;
  const value=drag.map.inverse(p.x,p.y).map(v=>Math.max(-15,Math.min(15,v)));
  states[mode].points[drag.index]=value;
  controls.querySelectorAll('[data-point="'+drag.index+'"]').forEach(input=>{
    input.value=Number(value[Number(input.dataset.axis)].toFixed(2));
  });
  schedule();
}
// Listen at the document level so dragging remains reliable when the
// plot is redrawn, or the pointer leaves the SVG.
document.addEventListener("pointermove",moveDrag);
document.addEventListener("pointerup",event=>{
  if(!drag || event.pointerId!==drag.id) return;
  moveDrag(event);
  drag=null; schedule();
});
document.addEventListener("pointercancel",event=>{
  if(!drag || event.pointerId!==drag.id) return;
  drag=null; schedule();
});
$("copy").addEventListener("click",async()=>{
  try {await navigator.clipboard.writeText($("snippet").textContent);$("copy").textContent="Copied!";}
  catch {const range=document.createRange();range.selectNodeContents($("snippet"));getSelection().removeAllRanges();getSelection().addRange(range);$("copy").textContent="Selected";}
  setTimeout(()=>$("copy").textContent="Copy Rust",1500);
});
switchMode("explore");
try {
  const response=await fetch("./clothoid.wasm");
  if(!response.ok) throw new Error("WASM file not found; build the playground first.");
  const {instance}=await WebAssembly.instantiate(await response.arrayBuffer(),{});
  engine=instance.exports;
  $("engine").classList.add("ready");
  $("engine").innerHTML='<span class="status-dot"></span> Rust / WASM ready';
  schedule();
} catch(error) {
  $("engine").classList.add("failed");
  $("engine").innerHTML='<span class="status-dot"></span> Engine unavailable';
  $("message").textContent="Unable to load the Rust engine: "+error.message;
  $("message").classList.add("visible");
}
