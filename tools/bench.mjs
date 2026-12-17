/** Repeated calls in one Node process, including the public JSON boundary. */
import { performance } from 'node:perf_hooks'
import { readFileSync, statSync } from 'node:fs'
import { analyze } from '../_build/js/release/build/api/api.js'

const jobs=['cantilever','portal','bridge','sweep','crossing','speeds','identify','mesh']
const results=[]
for(const name of jobs){
  const request=readFileSync(new URL('../examples/'+name+'.json',import.meta.url),'utf8')
  const invoke=()=>{
    const response=JSON.parse(analyze(request))
    if(!response.ok)throw Error(response.error)
    return response.result
  }
  for(let i=0;i<10;i++)invoke()
  const times=[]
  for(let i=0;i<60;i++){
    const start=performance.now()
    invoke()
    times.push(performance.now()-start)
  }
  times.sort((a,b)=>a-b)
  results.push({name,median_ms:(times[29]+times[30])/2,p95_ms:times[56]})
}
const bytes=path=>statSync(new URL(path,import.meta.url)).size
console.log(JSON.stringify({
  node:process.version,platform:process.platform,arch:process.arch,
  engine_bytes:bytes('../_build/js/release/build/api/api.js'),
  offline_page_bytes:bytes('../web/SpanLab.html'),
  warmup:10,repetitions:60,results
},null,2))
