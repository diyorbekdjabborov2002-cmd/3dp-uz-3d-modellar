const {chromium}=require('playwright');const fs=require('fs');
(async()=>{const b=await chromium.launch({args:['--use-gl=angle','--use-angle=swiftshader','--enable-unsafe-swiftshader']});
const p=await b.newPage({viewport:{width:1000,height:1300},deviceScaleFactor:1});
p.on('console',m=>console.log(m.text()));
await p.goto('http://localhost:8765/index.html');await p.evaluate(()=>window.ready);
const views={
 '01_umumiy':[-300,-560,250,0,0,95,30,0],
 '02_yon':[560,-200,200,0,0,95,30,0],
 '03_orta_qism':[-150,-230,130,0,0,110,25,0],
 '04_tepa_toj':[-90,-150,260,0,0,175,30,0],
 '05_overhang_xaritasi':[-300,-560,250,0,0,95,30,1],
 '06_overhang_pastdan':[-380,-420,-60,0,0,90,32,1]};
for(const [k,v] of Object.entries(views)){const d=await p.evaluate(v=>window.shot(...v),v);
 fs.writeFileSync(`/tmp/render/${k}.png`,Buffer.from(d.split(',')[1],'base64'));console.log(k);}
await b.close();})();
