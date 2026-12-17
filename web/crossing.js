function vibration(response){
  const {time,traces,exit_time,indicators}=response
  const indicator=indicators[0],trace=traces[0]
  const unit=trace.dof%3===2?'mrad':'mm'
  const last=time.at(-1), x=t=>76+758*t/last
  const peak=Math.max(Math.abs(indicator.signed_peak),Math.abs(indicator.static_peak.value))||1
  const y=v=>140-112*v/peak
  let drawing=`<rect x="${x(exit_time)}" y="16" width="${Math.max(0,834-x(exit_time))}" height="246" fill="#f1f5f7"/>`
  for(let i=-2;i<=2;i++){
    const v=peak*i/2
    drawing+=`<path stroke="${i?'#dce5e7':'#8a9ba3'}" d="M76 ${y(v)}H834"/><text x="66" y="${y(v)+5}" text-anchor="end">${fmt(v*1000)}</text>`
  }
  for(let j=0;j<=5;j++){
    const t=last*j/5
    drawing+=`<text x="${x(t)}" y="282" text-anchor="middle">${fmt(t)}</text>`
  }
  for(const [values,color,dash] of [[trace.quasi_static,'#bf4e24','7 5'],[trace.displacement,'#00796b','']]){
    const coords=time.map((t,i)=>[x(t).toFixed(3),y(values[i]).toFixed(4)].join(',')).join(' ')
    drawing+=`<polyline fill="none" stroke="${color}" stroke-width="2.5" stroke-dasharray="${dash}" points="${coords}"/>`
  }
  drawing+=`<path d="M${x(exit_time)} 16V262" stroke="#899ea9" stroke-dasharray="3 3"/><circle cx="${x(indicator.peak_time)}" cy="${y(indicator.signed_peak)}" r="5" fill="#00796b" stroke="white"/>`
  $('drawing').innerHTML=`<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 880 300" font-family="Consolas, monospace" font-size="14" fill="#526977" role="img" aria-label="动态与准静态位移">${drawing}</svg>`
  $('annotation').textContent='绿色为动态，橙色虚线为准静态。时间 (s) / 位移 ('+unit+')，灰色为离桥后阶段。'
  $('balance').textContent='DOF '+trace.dof+' · '+time.length+' 个采样点'
  metrics([['速度',response.speed,'m/s'],['动态极值',indicator.signed_peak*1000,unit],['动力放大系数',indicator.amplification,'倍']])
  table('各观测点的绝对峰值与出现时间',['自由度','单位','准静态峰值','动态峰值','时刻 · s','放大系数'],indicators.map(i=>[i.dof,i.dof%3===2?'mrad':'mm',Math.abs(i.static_peak.value*1000),Math.abs(i.signed_peak*1000),i.peak_time,i.amplification??'—']))
}
function survey(report){
  const head=report.runs[report.governing[0]],channel=head.indicators[0]
  metrics([['试算速度数',report.runs.length,'组'],['首观测点控制速度',head.speed,'m/s'],['动力放大系数',channel.amplification,'倍']])
  table('各速度下首个观测点的响应',['速度 · m/s','放大倍数','峰值时刻 · s','离桥时刻 · s','采样点'],report.runs.map(r=>[r.speed,r.indicators[0].amplification??'—',r.indicators[0].peak_time,r.exit_time,r.samples]))
}
