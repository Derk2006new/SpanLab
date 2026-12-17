// Geometry and forces use the same global basis as the core. All untrusted
// names and output strings are routed through textContent, never SVG markup.
function renderFrame(diagram, model, forces, field, probe) {
  const {nodes,members,supports,springs} = model
  const xs = nodes.map(p=>p.x), ys = nodes.map(p=>p.y)
  const [x0,x1,y0,y1] = [Math.min(...xs),Math.max(...xs),Math.min(...ys),Math.max(...ys)]
  const W=880, H=y1===y0?232:310
  const zoom=Math.min((W-158)/(x1-x0),(H-140)/(y1-y0))
  const px=x=>W/2+zoom*(x-x0-(x1-x0)/2)
  const py=y=>H/2+8-zoom*(y-y0-(y1-y0)/2)
  const vec=(i,x,u=0,v=0)=>{
    const m=members[i],a=nodes[m.a],b=nodes[m.b]
    const dx=b.x-a.x,dy=b.y-a.y,L=Math.hypot(dx,dy)
    return [px(a.x+(dx*(x+u)-dy*v)/L),py(a.y+(dy*(x+u)+dx*v)/L)]
  }
  const line=(a,b,color,width=2,dash='')=>`<line x1="${a[0]}" y1="${a[1]}" x2="${b[0]}" y2="${b[1]}" stroke="${color}" stroke-width="${width}" stroke-dasharray="${dash}"/>`
  const label=(x,y,t,c='#486172',anchor='middle')=>`<text x="${x}" y="${y}" fill="${c}" font-family="Consolas, monospace" font-size="14" text-anchor="${anchor}">${t}</text>`
  const base='#435d6e',orange='#cc5428',teal='#00796b'
  let world='',load='',pins='',overlay='',measure=''
  // Scale only for display. Include analytical turning points in the scale.
  let peak=0
  const rows=diagram.diagrams.map(d=>{
    const points=d.x.map((x,i)=>({x,value:d.values[i]}))
    for(const r of d.critical){
      const same=points.findIndex(p=>p.x===r.x && !p.cut)
      if(same>=0) points.splice(same,1)
      points.push({...r,cut:true})
    }
    if(field==='shape'){
      for(const m of d.motion) points.push({x:m.x,value:m})
    }
    points.sort((a,b)=>a.x-b.x)
    for(const p of points){
      const f=p.value
      peak=Math.max(peak,field==='shape'?Math.hypot(f.u,f.v):Math.abs(f[field]))
    }
    return [d.bar,points]
  })
  const gain=peak>1e-14 ? (H===232?48:32)/(peak*zoom) : 0
  for(const [bar,points] of rows){
    const {a,b}=members[bar], A=[px(xs[a]),py(ys[a])],B=[px(xs[b]),py(ys[b])]
    world+=line(A,B,base,3)
    const trace=points.map(({x,value:f})=>field==='shape'?vec(bar,x,gain*f.u,gain*f.v):vec(bar,x,0,-gain*f[field]))
    const coords=trace.map(v=>v.join(',')).join(' ')
    if(field!=='shape') overlay+=`<polygon points="${A.join(',')} ${coords} ${B.join(',')}" fill="#009b8622"/>`
    overlay+=`<polyline points="${coords}" stroke="${teal}" fill="none" stroke-linejoin="round" stroke-width="3"/>`
    if(y1===y0 && members.length<=8){
      const z=H-22
      measure+=line([A[0],z],[B[0],z],'#90a4ae',1)
      for(const X of [A[0],B[0]]) measure+=line([X-3,z+4],[X+3,z-4],base,1.3)
      const text=fmt(Math.abs(xs[a]-xs[b]))+' m',mid=(A[0]+B[0])/2
      measure+=`<rect x="${mid-36}" y="${z-9}" width="72" height="19" fill="white"/>`+label(mid,z+5,text)
    }
  }
  if(probe && !['displacement','reaction'].includes(probe.kind)){
    const [cx,cy]=vec(probe.index,probe.x)
    measure+=line([cx,cy-65],[cx,cy+60],'#486da3',1.4,'4 4')
    measure+=label(cx,cy-72,'S','#486da3')
  }
  const arrow=(a,b,thick=2)=>{
    const dx=b[0]-a[0],dy=b[1]-a[1],len=Math.hypot(dx,dy)
    if(len<.1) return ''
    const ex=dx/len,ey=dy/len,w=Math.min(9,len*.55)
    const l=[b[0]-ex*w+ey*w*.44,b[1]-ey*w-ex*w*.44],r=[l[0]-ey*w*.88,l[1]+ex*w*.88]
    return line(a,b,orange,thick)+`<polygon fill="${orange}" points="${l} ${b} ${r}"/>`
  }
  function force(X,Y,fx,fy){
    const norm=Math.hypot(fx,fy)
    if(!norm) return
    const a=[X-47*fx/norm,Y+47*fy/norm]
    load+=arrow(a,[X-6*fx/norm,Y+6*fy/norm],2.4)
    if(forces.points.length+forces.nodal.length<=12) load+=label(a[0],a[1]+(fy>0?18:-7),fmt(norm/1000)+' kN',orange)
  }
  for(const p of forces.points){
    const m=members[p.bar],dx=xs[m.b]-xs[m.a],dy=ys[m.b]-ys[m.a],l=Math.hypot(dx,dy)
    force(...vec(p.bar,p.x),(p.px*dx-p.py*dy)/l,(p.px*dy+p.py*dx)/l)
  }
  const nodal=Array(3*nodes.length).fill(0)
  for(const v of forces.nodal) nodal[v.dof]+=v.value
  for(const q of forces.lines){
    const max=Math.max(Math.hypot(q.qx0,q.qy0),Math.hypot(q.qx1,q.qy1))
    if(!max) continue
    const scale=36/(max*zoom), n=Math.max(2,Math.ceil((q.x1-q.x0)*zoom/32))
    let prior=null
    for(let j=0;j<=n;j++){
      const t=j/n,x=q.x0+(q.x1-q.x0)*t
      const a=vec(q.bar,x,-(q.qx0*(1-t)+q.qx1*t)*scale,-(q.qy0*(1-t)+q.qy1*t)*scale)
      if(prior) load+=line(prior,a,orange,1.5)
      prior=a
      load+=arrow(a,vec(q.bar,x),1.3)
    }
  }
  nodes.forEach(({x,y},i)=>{
    const X=px(x),Y=py(y)
    const fixed=[0,1,2].map(t=>supports.some(s=>s.dof===3*i+t))
    if(fixed[0]||fixed[1]){
      if(fixed.every(Boolean)){
        pins+=line([X-15,Y+5],[X+15,Y+5],base,3)
        for(let j=-12;j<=12;j+=6) pins+=line([X+j,Y+5],[X+j-5,Y+12],base,1.5)
      }else{
        pins+=`<g transform="translate(${X} ${Y}) rotate(${fixed[1]?0:90})"><path d="M0 3L-10 18H10Z M-13 23H13" stroke="${base}" stroke-width="2" fill="white"/>${fixed[0]&&fixed[1]?'<path d="M-8 18v5 M0 18v5 M8 18v5" stroke="#435d6e"/>':''}</g>`
      }
    }
    pins+=`<circle cx="${X}" cy="${Y}" r="4.5" fill="white" stroke="${base}" stroke-width="2.5"/>`
    if(nodes.length<=14)pins+=label(X+12,Y+17,String(i),base,'start')
    force(X,Y,nodal[3*i],nodal[3*i+1])
    if(nodal[3*i+2]) load+=label(X-24,Y-12,nodal[3*i+2]>0?'↶':'↷',orange)
  })
  const svg=`<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${W} ${H}" role="img" aria-label="原结构与求解结果">${measure}${world}${overlay}${pins}${load}</svg>`
  if(/NaN|Infinity/.test(svg))throw Error('坐标范围超出图形显示能力')
  $('drawing').innerHTML=svg
  const fieldName={axial:'轴力',shear:'剪力',moment:'弯矩'}
  $('annotation').textContent=field==='shape'?'绿色 · 变形放大 '+fmt(gain)+' 倍':'绿色 · '+fieldName[field]+'绝对峰值 '+fmt(peak/1000)+(field==='moment'?' kN·m':' kN')
  $('balance').textContent='功平衡相对误差 '+diagram.energy.relative_defect.toExponential(1)+(springs.length?' · 弹簧见输入':'')
}

function drawTrack(result,j,x,current){
  const t=result.tracks[j],W=880,H=160,l=82,r=W-25
  const [scale,unit]=units(result.probes[j])
  const top=Math.max(0,t.maximum.value),bot=Math.min(0,t.minimum.value)
  const X=u=>l+u/result.finish*(r-l),Y=y=>16+107*(top-y)/(top-bot||1)
  let plot=''
  for(let i=0;i<3;i++){
    const y=bot+(top-bot)*i/2
    if(i>0&&top===bot)continue
    plot+=`<path d="M${l} ${Y(y)}H${r}" stroke="#d8e3e6"/><text x="${l-9}" y="${Y(y)+4}" text-anchor="end">${fmt(y*scale)}</text>`
  }
  for(let i=0;i<=5;i++){
    const x=result.finish*i/5
    plot+=`<text x="${X(x)}" y="149" text-anchor="middle">${fmt(x)}</text>`
  }
  plot+=`<path d="M${l} ${Y(0)}H${r}" stroke="#8da2ae" stroke-width="1.4"/>`
  // Plot each open piece separately so that a shear jump has no fictitious ramp.
  for(const piece of t.pieces){
    const p=piece.slope||piece, coeff=[p.c0,p.c1,p.c2,p.c3]
    let line=''
    for(let k=0;k<=20;k++){
      const z=k/10-1,u=p.x0+(p.x1-p.x0)*k/20
      const v=piece.slope?piece.initial+(p.x1-p.x0)/2*coeff.reduce((s,c,i)=>s+c*(z**(i+1)-(-1)**(i+1))/(i+1),0):((p.c3*z+p.c2)*z+p.c1)*z+p.c0
      line+=(k?'L':'M')+X(u)+' '+Y(v)
    }
    plot+=`<path d="${line} L${X(p.x1)} ${Y(0)} H${X(p.x0)}Z" fill="#009c8514"/><path d="${line}" stroke="#00796b" fill="none" stroke-width="2.5"/>`
  }
  plot+=`<path d="M${X(x)} 8V126" stroke="#cd5527" stroke-width="1.5" stroke-dasharray="4 3"/><circle cx="${X(x)}" cy="${Y(current)}" r="5.5" fill="#cd5527" stroke="white" stroke-width="2"/>`
  $('plot').innerHTML=`<svg viewBox="0 0 ${W} ${H}" font-family="Consolas, monospace" font-size="13" fill="#526977" role="img" aria-label="移动荷载沿路径的响应曲线">${plot}</svg>`
  $('plot').title='横轴为前缘行程 (m)，纵轴为当前响应 ('+unit+')'
}
