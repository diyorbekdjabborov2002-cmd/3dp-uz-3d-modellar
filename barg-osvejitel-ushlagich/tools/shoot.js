// usage: node shoot.js <outdir>   (serve tools/ dir with model.stl, ball.stl, node_modules/three on :8765)
const {chromium}=require('playwright');const fs=require('fs');const out=process.argv[2]||'.';
(async()=>{const b=await chromium.launch({args:['--use-gl=angle','--use-angle=swiftshader','--enable-unsafe-swiftshader']});
const p=await b.newPage({viewport:{width:1000,height:1100},deviceScaleFactor:2});
p.on('console',m=>console.log(m.text()));
await p.goto('http://localhost:8765/render.html');await p.evaluate(()=>window.ready);
const views={
 '01_shar_bilan':[-260,-330,230,0,0,62,21,0,1],
 '02_umumiy':[-260,-330,230,0,0,55,21,0,0],
 '03_old':[0,-430,75,0,0,55,21,0,0],
 '04_tepadan':[-90,-200,480,0,0,50,24,0,0],
 '05_overhang_xaritasi':[-260,-330,200,0,0,55,21,1,0],
 '06_overhang_pastdan':[-300,-330,-40,0,0,55,21,1,0]};
for(const [k,v] of Object.entries(views)){const d=await p.evaluate(v=>window.shot(...v),v);
 fs.writeFileSync(`${out}/${k}.png`,Buffer.from(d.split(',')[1],'base64'));console.log(k);}
await b.close();})();
