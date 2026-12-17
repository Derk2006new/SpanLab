const examples=__EXAMPLES__
const library=URL.createObjectURL(new Blob([Uint8Array.from(atob('__LIBRARY__'),c=>c.charCodeAt(0))],{type:'text/javascript'}))
const $=id=>document.getElementById(id)
const presets={
  bridge:['三轴车过桥','两跨连续梁 · 三轴车','车辆由右向左驶过 10 m 和 6 m 两跨。蓝色 S 线为左端起 7.875 m 的观测截面。拖动行程或点击曲线，查看对应的静力解。'],
  sweep:['分布荷载过桥','两跨连续梁 · 分布荷载','两段均布荷载依次驶入桥面，接触长度分别为 2.4 m 和 2 m。程序对每段影响线积分，搜索前后缘经过节点和截面时的响应。'],
  crossing:['速度与振动','简支梁 · 不同速度下的跨中挠度','拖动速度系数，观察 10 kN 集中力匀速通过 20 m 简支梁的响应。保留前四阶模态，阻尼比 2%。峰值按采样点统计，未计车桥耦合。'],
  portal:['门式刚架','门式刚架 · 侧风与屋面荷载','两端固结，左上节点承受水平风力，屋面竖向荷载沿梁长线性增加。切换弯矩图，观察梁柱节点的受力。'],
  opensees:['三杆桁架','OpenSees · 三杆桁架','复算 OpenSees 文档中的三杆算例，已从 kip、in 换算为 SI。原文节点 4 对应本图节点 3，基准水平位移约 13.464 mm。'],
  identify:['荷载反演','悬臂梁 · 由观测反推荷载','用根部反力、反力矩和端部位移、转角四个合成读数，估计跨中与端部的未知集中力。滑块统一缩放读数标准差，可观察估计不确定度的变化。'],
  stress:['箱形截面应力','空心矩形 · 组合正应力','截面外轮廓 240 × 400 mm，腹板 12 mm，上下翼缘 20 mm。先更新截面刚度，再用同一位置的轴力与弯矩计算上下缘应力。'],
  mesh:['Gmsh 网格','Gmsh · 悬臂梁网格','由 Gmsh 生成的 MSH 2.2 网格。按物理组指定材料、固定端与端部集中力。导出的结果网格可在 Gmsh 中查看 10 个视图。']
}
const names={...Object.fromEntries(Object.entries(presets).map(([k,v])=>[k,v[0]])),modes:'固有模态',convergence:'频率收敛',refine:'网格细分',spectrum:'反应谱',history:'时程',harmonic:'谐响应',combinations:'工况组合',box:'截面几何',cantilever:'静力',vehicle:'轮轴定位',block:'分布定位'}
Object.assign(names,{speeds:'速度扫描',peak_check:'时程峰值复查',crossing_convergence:'动态过桥收敛'})
const labels={at:'此刻',before:'到达前极限',after:'经过后极限'}
const empty={nodal:[],points:[],lines:[],strains:[]}
let analyze, key, job, result, position=0, sensor=0, field='shape', timer, selectedPeak, shown
const fmt=v=>Number.isFinite(v)? Math.abs(v)<1e-10?'0':String(+v.toPrecision(5)):'—'
const units=p=>['u','v'].includes(p.kind)||p.kind==='displacement'&&p.index%3!==2?[1000,'mm']:p.kind==='rotation'||p.kind==='displacement'?[1000,'mrad']:p.kind==='moment'||p.kind==='reaction'&&p.index%3===2?[.001,'kN·m']:[.001,'kN']
function solve(data){
  const response=JSON.parse(analyze(typeof data==='string'?data:JSON.stringify(data)))
  if(!response.ok) throw Error(response.error)
  return response.result
}
function download(filename,text,type='application/json'){
  const a=document.createElement('a')
  a.href=URL.createObjectURL(new Blob([text],{type}))
  a.download=filename
  a.click()
  setTimeout(()=>URL.revokeObjectURL(a.href),3000)
}
function metrics(values){
  $('metrics').replaceChildren(...values.map(([title,value,unit])=>{
    const d=document.createElement('div'),l=document.createElement('span'),s=document.createElement('strong'),u=document.createElement('em')
    l.textContent=title
    s.textContent=fmt(value)+' '
    u.textContent=unit
    s.append(u);d.append(l,s);return d
  }))
}
function table(title,columns,rows){
  const h=document.createElement('h2'), t=document.createElement('table')
  h.textContent=title
  for(const [i,row] of [columns,...rows].entries()){
    const tr=t.insertRow()
    for(const v of row){
      const td=document.createElement(i?'td':'th')
      td.textContent=typeof v==='number'?fmt(v):v
      tr.append(td)
    }
  }
  $('table').replaceChildren(h,t)
}
function staticStats(model,d){
  const nodes=d.diagrams.flatMap(b=>b.motion)
  const max=(a,field)=>a.reduce((v,p)=>Math.max(v,Math.abs(p[field])),0)
  const force=d.diagrams.flatMap(b=>b.critical.map(p=>p.value))
  const axis=model.members.every(m=>m.truss)
  metrics([['最大水平位移 |ux|',max(nodes,'dx')*1000,'mm'],['最大竖向位移 |uy|',max(nodes,'dy')*1000,'mm'],axis?['最大轴力 |N|',max(force,'axial')/1000,'kN']:['最大弯矩 |M|',max(force,'moment')/1000,'kN·m']])
  const s=d.solution
  table('节点位移与支反力',['节点','ux · mm','uy · mm','θ · mrad','Rx · kN','Ry · kN','Mz · kN·m'],model.nodes.map((_,i)=>[i,...s.displacements.slice(3*i,3*i+3).map(x=>x*1000),...s.reactions.slice(3*i,3*i+3).map(x=>x/1000)]))
}
function replay(){
  const rolling=job.operation==='moving'||job.operation==='sweep'
  let {model,load=empty}=job, probes, values
  if(rolling){
    probes=job.probes
    const step=solve({...job,operation:job.operation==='moving'?'vehicle':'block',position})
    load=step.load;values=step.values
  }else if(job.operation==='identify') load=result.fit.reconstructed
  else if(job.operation==='stress')model=result.model
  else if(['mesh','refine','vehicle','block'].includes(job.operation)){
    model=result.model||model;load=result.load
  }
  const visual=['static','diagram','mesh','stress','identify','refine','vehicle','block'].includes(job.operation)||rolling
  $('travel').hidden=!rolling
  for(const k of ['picture','metrics','table','svg']) $(k).hidden=!visual
  const dynamic=job.operation==='crossing'
  $('picture').querySelector('h2').textContent=dynamic?'位移时程':'结构与响应'
  $('field').hidden=dynamic
  $('raw').open=!(visual||dynamic||job.operation==='speeds')
  if(dynamic||job.operation==='speeds'){
    $('metrics').hidden=$('table').hidden=false
    if(dynamic){
      $('picture').hidden=$('svg').hidden=false
      vibration(result)
    }else survey(result)
    return
  }
  if(!visual)return
  const diagram=solve({operation:'diagram',model,load,intervals:Math.min(48,Math.floor(65536/model.members.length)-1)})
  renderFrame(diagram,model,load,field,probes?.[sensor])
  document.querySelectorAll('[data-field]').forEach(b=>b.classList.toggle('on',b.dataset.field===field))
  if(rolling){
    const track=result.tracks[sensor],current=values[sensor], [scale,unit]=units(probes[sensor])
    const {maximum,minimum}=track
    drawTrack(result,sensor,position,current)
    $('position').value=position*10000/result.finish
    $('station').textContent=position.toFixed(3)+' m'
    metrics([['当前位置',current*scale,unit],['全程最大值',maximum.value*scale,unit],['全程最小值',minimum.value*scale,unit]])
    const text=p=>fmt(p.position)+' m（'+labels[p.side]+'）'
    $('hint').textContent='横轴为前缘行程，纵轴单位为 '+unit+'。最大值位于 '+text(maximum)+'，最小值位于 '+text(minimum)+'。'+(selectedPeak&&selectedPeak.side!=='at'?'跳跃处显示该位置实际值，单侧极限可见峰值栏。':'')
    table('同步观测值',['观测量','当前','最小','最大','单位'],probes.map((p,i)=>{
      const [s,u]=units(p),r=result.tracks[i]
      return [p.name,s*values[i],s*r.minimum.value,s*r.maximum.value,u]
    }))
  }else if(job.operation==='identify'){
    const f=result.fit
    metrics([['估计参数',f.estimates.length,'项'],['卡方统计量',f.chi_square,''],['残差自由度',f.degrees_of_freedom,'']])
    table('拟合系数与未布点位置预测',['参数 / 预测量','估计值','标准误','单位'],[...f.estimates.map(e=>[e.name,e.scale,e.standard_error,'倍']),...result.targets.map((p,i)=>{
      const [s,u]=units(p)
      return [p.name,result.mean[i]*s,result.standard_error[i]*s,u]
    })])
  }else if(job.operation==='stress'){
    const r=result.range
    metrics([['截面净面积',result.properties.area*1e6,'mm²'],['上缘最大正应力',r.top.maximum.stress/1e6,'MPa'],['下缘最小正应力',r.bottom.minimum.stress/1e6,'MPa']])
    table('组合应力控制点',['位置','距杆端 a · m','轴力 · kN','弯矩 · kN·m','正应力 · MPa'],[['上缘最大',r.top.maximum],['上缘最小',r.top.minimum],['下缘最大',r.bottom.maximum],['下缘最小',r.bottom.minimum]].map(([s,p])=>[s,p.x,p.axial/1000,p.moment/1000,p.stress/1e6]))
  }else staticStats(model,diagram)
  if(job.operation==='mesh'){
    const b=document.createElement('button')
    b.textContent='下载 Gmsh 结果 ↓'
    b.onclick=()=>download('SpanLab.msh',result.result_msh,'text/plain')
    $('table').append(b)
  }
}
function pause(){
  clearInterval(timer);timer=null;$('play').textContent='▶'
}
function fail(err){
  pause();$('report').hidden=true;$('error').textContent=err.message;$('error').hidden=false
  $('save').disabled=true;$('svg').disabled=true
}
function start(name,input,answer){
  pause()
  key=name;job=input;result=answer;sensor=0
  $('error').hidden=true
  for(const k of ['save','svg'])$(k).disabled=false
  $('report').hidden=false
  const preset=presets[name]
  $('heading').textContent=preset?.[1]||'自定义任务 · '+job.operation
  $('caption').textContent=preset?.[2]||'计算结果来自本页内置的 MoonBit 求解器。可编辑输入或下载完整结果。'
  $('kind').textContent='SPANLAB   /   '+job.operation.toUpperCase()
  const model=job.model||result.model
  $('meta').textContent=model?model.nodes.length+' 节点  ·  '+model.members.length+' 杆件':''
  $('control').hidden=!preset
  $('scaleTitle').textContent=name==='identify'?'噪声系数':name==='crossing'?'速度系数':'荷载系数'
  $('factor').textContent=fmt(+$('scale').value/100)+' ×'
  $('payload').textContent=''
  shown=JSON.stringify(result,null,2)
  $('payload').textContent=shown.length<500000?shown:shown.slice(0,500000)+'\\n… 数据较多，可下载完整结果。'
  document.querySelectorAll('nav button').forEach(b=>b.classList.toggle('on',b.id==='case-'+key))
  if(['moving','sweep'].includes(job.operation)){
    $('probe').replaceChildren(...job.probes.map((p,i)=>new Option(p.name,String(i))))
    selectedPeak=result.tracks[0].maximum
    position=selectedPeak.position
  }
  replay()
}
function preset(name,reset=true){
  try{
    if(reset){$('scale').value=100;field=name==='opensees'?'axial':name==='portal'?'moment':'shape'}
    const data=structuredClone(examples[name]),k=Number($('scale').value)/100
    if(name==='crossing')data.input.speed*=k
    else for(const a of data.axles||[])a.weight*=k
    for(const b of data.blocks||[])b.intensity*=k
    for(const n of data.load?.nodal||[])n.value*=k
    for(const p of data.point_forces||[]){p.fx*=k;p.fy*=k}
    for(const q of data.load?.lines||[])for(const f of ['qx0','qx1','qy0','qy1'])q[f]*=k
    for(const r of data.readings||[])r.sigma*=k
    start(name,data,solve(data))
  }catch(e){fail(e)}
}
function move(x,peak=null){
  position=Math.max(0,Math.min(result.finish,x))
  selectedPeak=peak
  try{replay()}catch(e){fail(e)}
}
function seek(which){
  pause()
  const p=result.tracks[sensor][which]
  move(p.position,p)
}
function listen(){
  Object.keys(presets).forEach((k,i)=>{
    const b=document.createElement('button'),n=document.createElement('b')
    n.textContent=String(i+1).padStart(2,'0');b.id='case-'+k
    b.append(n,presets[k][0]);b.onclick=()=>preset(k)
    $('presets').append(b)
  })
  $('scale').oninput=()=>preset(key,false)
  $('reset').onclick=()=>preset(key)
  $('field').onclick=e=>{if(e.target.dataset.field){field=e.target.dataset.field;replay()}}
  $('probe').onchange=e=>{sensor=+e.target.value;seek('maximum')}
  $('position').oninput=e=>{pause();move(+e.target.value/10000*result.finish)}
  $('plot').onclick=e=>{
    const box=$('plot').firstElementChild.getBoundingClientRect()
    pause();move(((e.clientX-box.left)/box.width*880-82)/773*result.finish)
  }
  $('play').onclick=()=>{
    if(timer)return pause()
    if(position>=result.finish)move(0)
    $('play').textContent='Ⅱ'
    timer=setInterval(()=>{move(position+result.finish/180);if(position>=result.finish)pause()},50)
  }
  $('min').onclick=()=>seek('minimum');$('max').onclick=()=>seek('maximum')
  $('save').onclick=()=>download('spanlab-'+job.operation+'.json',shown)
  $('svg').onclick=()=>download('spanlab-'+field+'.svg',$('drawing').innerHTML,'image/svg+xml')
  const select=$('example')
  select.add(new Option('当前输入',''))
  for(const [k,name] of Object.entries(names))select.add(new Option(name,k))
  select.onchange=()=>{$('source').value=JSON.stringify(examples[select.value]||job,null,2)}
  $('edit').onclick=()=>{
    pause();select.value='';select.onchange();$('editorError').hidden=true;$('editor').showModal()
  }
  $('request').onclick=()=>download('spanlab-input.json',$('source').value)
  $('cancel').onclick=()=>$('editor').close()
  $('open').onclick=()=>$('file').click()
  $('file').onchange=async e=>{
    const f=e.target.files[0]
    if(f){
      if(f.size>16777216)return showError(Error('文件超过 16 MiB'))
      $('source').value=await f.text();select.value='';e.target.value=''
    }
  }
  function showError(e){$('editorError').textContent=e.message;$('editorError').hidden=false}
  $('apply').onclick=()=>{
    const raw=$('source').value
    let answer
    try{answer=solve(raw)}catch(e){showError(e);return}
    $('editor').close()
    try{field='shape';start(null,JSON.parse(raw),answer)}catch(e){fail(e)}
  }
}
try {
  analyze=(await import(library)).analyze
  URL.revokeObjectURL(library)
  listen();preset('bridge')
}catch(e){fail(e)}
