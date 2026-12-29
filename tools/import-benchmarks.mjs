// Run from the site root with the reviewed public directory as argument.
import {readFileSync,writeFileSync,realpathSync,mkdirSync,existsSync} from 'node:fs'
import {resolve,dirname} from 'node:path'
import {createHash} from 'node:crypto'
import assert from 'node:assert/strict'
assert(process.argv[2])
const source=realpathSync(process.argv[2]), file='tools/benchmarks.json'
const read=f=>JSON.parse(readFileSync(f))
const old=read(file), published=read(resolve(source,'cards.json'))
const rows=process.argv.includes('--sources-only')?old.map(row=>{
 const approved=published.find(r=>r.id===row.id)
 assert(approved && (!row.code||approved.code))
 if(row.code||!approved.code)return row
 assert(/^[0-9a-f]{40}$/.test(approved.source_verified_commit))
 const {code,manifest,source_verified_commit,...model}=approved
 for(const key of Object.keys(model))assert.deepEqual(row[key],model[key],row.id+': '+key)
 return {...row,code,manifest,source_verified_commit}
}):published
const digest=b=>createHash('sha256').update(b).digest('hex')
const files=new Map()
for(const r of rows){
 assert(/^[\w-]+$/.test(r.id)&&!['rupt4','rupt9','ther3','dyna8'].includes(r.id))
 assert(!r.manifest||r.code)
 for(const [key,pattern] of Object.entries({poster:/\.png$/,animation:/\.gif$/,code:/^case\.py$/,manifest:/^agentfem\.toml$/})){
  const path=r[key]
  if(!path && ['code','manifest'].includes(key))continue
  assert(path.startsWith('assets/'+r.id+'/')&&/^assets\/[\w-]+\/[\w.-]+$/.test(path)&&pattern.test(path.split('/')[2])&&!files.has(path))
  const src=resolve(source,path),dst='benchmarks/'+path
  assert.equal(src,realpathSync(src))
  const b=readFileSync(src)
  if(key==='poster'||key==='animation')assert.equal(digest(b),key==='poster'?r.png_sha256:r.gif_sha256)
  else{
   assert(!/\/(Users|home|tmp|private)\/|BEGIN PRIVATE|password|token|secret/i.test(b.toString()))
   r[key+'_sha256']=digest(b)
  }
  files.set(path,b)
 }
 const previous=old.find(x=>x.id===r.id)
 if(previous?.zh)r.zh=previous.zh
}
assert.equal(rows.length,new Set(rows.map(r=>r.id)).size)
assert(old.every(x=>rows.some(r=>r.id===x.id)))
assert(!/\/(Users|private|home|tmp)\//.test(JSON.stringify(rows)))
for(const [path,b] of files){
 const dst='benchmarks/'+path
 if(existsSync(dst)&&readFileSync(dst).equals(b))continue
 mkdirSync(dirname(dst),{recursive:true})
 writeFileSync(dst,b)
}
const rank=id=>old.findIndex(x=>x.id===id)+1||Infinity
rows.sort((a,b)=>rank(a.id)-rank(b.id))
writeFileSync(file,JSON.stringify(rows,null,2)+'\n')
console.log(rows.length,files.size)
