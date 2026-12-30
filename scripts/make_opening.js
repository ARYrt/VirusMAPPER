// Draws the opening animation at the top of the README.
//
//     node scripts/make_opening.js OUT_FOLDER
//     node scripts/make_opening.js OUT_FOLDER 7 20 34     (stills at these seconds)
//
// One line of light runs through five stations: reads, search, depth, call and
// report. The figures are real: opening.json holds the depth, the identities,
// the read counts and the first report page of a run of the bundled sample
// demo_positive. The row of coloured letters and the moving reads are drawings.
//
// Every frame is drawn from the time alone, so two runs give the same pictures.
// Needs Playwright and ffmpeg. Writes opening.gif and opening.mp4.
const { chromium } = require("playwright");
const { execFileSync } = require("child_process");
const fs = require("fs");
const os = require("os");
const path = require("path");
const { pathToFileURL } = require("url");

const [out, ...seconds] = process.argv.slice(2);
const WEB = path.join(__dirname, "..", "virusmapper", "gui", "web");
const D = JSON.parse(fs.readFileSync(path.join(__dirname, "opening.json"), "utf8"));
const css = fs.readFileSync(path.join(WEB, "palette.css"), "utf8");
const icon = fs.readFileSync(path.join(WEB, "icon.svg"), "utf8");
const page = D.page.replace('<svg ', '<svg width="450" height="636.4" ');
const html = `<!doctype html><meta charset="utf-8"><style>${css}
*{box-sizing:border-box}body{margin:0;width:1280px;height:720px;overflow:hidden;background:radial-gradient(ellipse at 50% 38%,#1c2740,#0e131d 78%);color:var(--ink);font-family:Inter,"Liberation Sans",Arial,sans-serif}
#floor{position:absolute;left:-1400px;top:455px;width:4100px;height:900px;transform-origin:50% 0;background-image:linear-gradient(#5f86d833 1px,transparent 1px),linear-gradient(90deg,#5f86d833 1px,transparent 1px);background-size:90px 90px;-webkit-mask:linear-gradient(transparent,#000 30%,transparent 95%)}
#stage{position:absolute;inset:0;perspective:1500px}#world{position:absolute;left:640px;top:385px;width:0;height:0;transform-style:preserve-3d}
svg.w{position:absolute;left:0;top:0;overflow:visible}text{fill:var(--ink)}.h{font-size:34px;font-weight:650}.s{font-size:19px;fill:var(--ink-2)}.mono{font-family:"Liberation Mono",monospace;font-size:17px;fill:#9dbeff}
#end{position:absolute;inset:0;text-align:center}#end h1{font-size:64px;margin:0;letter-spacing:-.02em}#end p{margin:0;color:var(--ink-2);font-size:23px}
#vig{position:absolute;inset:0;background:radial-gradient(ellipse at center,transparent 55%,#080b12cc)}</style>
<div id="stage"><div id="floor"></div><div id="world"><svg class="w" width="1" height="1" id="s"></svg></div></div><div id="vig"></div><div id="end"></div>
<script>
const D=${JSON.stringify({ v: D.v })},ICON=${JSON.stringify(icon)},PAGE=${JSON.stringify(page)};
const E=(x)=>{x=Math.min(1,Math.max(0,x));return x*x*x*(x*(6*x-15)+10)},A=(t,a,b)=>E((t-a)/(b-a)),M=(a,b,k)=>a+(b-a)*k;
let seed=7;const R=()=>(seed=(seed*16807)%2147483647)/2147483647;
// Where the stations stand, and when the camera is at each: [second, place].
const S=[0,1250,2500,3850,5150]; // reads, search, depth, answer, report
const X0=-1250; // the title
const T=[[0,X0],[3,X0],[4.8,S[0]],[9.3,S[0]],[11.1,S[1]],[15,S[1]],[16.8,S[2]],[21.8,S[2]],[23.6,S[3]],[29,S[3]],[30.8,S[4]],[36,S[4]]];
const cam=(t)=>{for(let i=1;i<T.length;i++)if(t<=T[i][0])return M(T[i-1][1],T[i][1],E((t-T[i-1][0])/(T[i][0]-T[i-1][0])));return S[4]};
const wave=(x)=>150+16*Math.sin(x/210);
let line='';for(let x=X0-900;x<=S[4]+900;x+=20)line+=(line?'L':'M')+x+' '+wave(x).toFixed(1);
const B='ACGT',col={A:'#6295ff',C:'#5ac8fa',G:'#94b43b',T:'#acb8ce'};
const reads=[...Array(26)].map((_,i)=>{const twin=i%2?i-1:i;return{y:-150+Math.floor(i/2)*19,twin:i%2,x:-330+R()*90,s:''}});
reads.forEach((r,i)=>{r.s=i%2?reads[i-1].s:[...Array(20)].map(()=>B[Math.floor(R()*4)]).join('')});
const fly=[...Array(60)].map(()=>({p:R(),y:(R()-.5)*150,l:22+R()*30,c:R()}));
const glow='<defs><filter id="g" x="-50%" y="-50%" width="200%" height="200%"><feGaussianBlur stdDeviation="5"/></filter><linearGradient id="hill" x1="0" y1="0" x2="0" y2="1"><stop offset="0" stop-color="#6295ff"/><stop offset="1" stop-color="#6295ff" stop-opacity=".12"/></linearGradient><linearGradient id="hill2" x1="0" y1="0" x2="0" y2="1"><stop offset="0" stop-color="#5ac8fa"/><stop offset="1" stop-color="#5ac8fa" stop-opacity=".1"/></linearGradient></defs>';
const say=(x,y,h,s,o)=>'<g opacity="'+o+'"><text class="h" x="'+x+'" y="'+y+'">'+h+'</text><text class="s" x="'+x+'" y="'+(y+30)+'">'+s+'</text></g>';
const hill=(v,x,y,w,h,grow,fill)=>{const m=62,n=v.depth.length;let p='M'+x+' '+y;v.depth.forEach((d,i)=>{const k=Math.max(0,Math.min(1,grow*1.35-i/n*.35));p+='L'+(x+w*i/n).toFixed(1)+' '+(y-h*d/m*E(k)).toFixed(1)});return '<path d="'+p+'L'+(x+w)+' '+y+'Z" fill="url(#'+fill+')"/>'};
const disk=(x,y,w,c)=>'<path d="M'+(x-w)+' '+y+'a'+w+' '+w*.3+' 0 0 1 '+2*w+' 0v52a'+w+' '+w*.3+' 0 0 1 '+-2*w+' 0z" fill="#1e2c4d" stroke="'+c+'" stroke-width="2"/><ellipse cx="'+x+'" cy="'+y+'" rx="'+w+'" ry="'+w*.3+'" fill="#2b4272" stroke="'+c+'" stroke-width="2"/>';
function draw(t){
 const c=cam(t),v=(cam(t+.02)-cam(t-.02))/.04,back=A(t,36,37.4),zoom=1.02*M(1,.55,back);
 document.getElementById('world').style.transform='rotateY('+(-v/1500*13)+'deg) scale('+zoom+') translateX('+-c+'px)';
 document.getElementById('floor').style.transform='perspective(520px) rotateX(63deg)';document.getElementById('floor').style.backgroundPositionX=(-c*.9)+'px';
 const near=(i)=>Math.max(0,1-Math.abs(c-S[i])/900),at=(i)=>t-T[2+2*i][0];let o=glow;
 // the line, and light that runs along it
 o+='<path d="'+line+'" fill="none" stroke="#3a6fea" stroke-width="7" filter="url(#g)" opacity=".8"/><path d="'+line+'" fill="none" stroke="#8fb4ff" stroke-width="2.4"/>';
 for(let i=0;i<34;i++){const x=X0-900+((i*230+t*150)%7800);o+='<circle cx="'+x+'" cy="'+wave(x)+'" r="4" fill="#dfeaff"/><circle cx="'+x+'" cy="'+wave(x)+'" r="9" fill="#6295ff" filter="url(#g)"/>'}
 S.concat(X0).forEach((x)=>{o+='<ellipse cx="'+x+'" cy="'+(wave(x)+3)+'" rx="86" ry="17" fill="#1a2744" stroke="#6295ff" stroke-width="2"/><ellipse cx="'+x+'" cy="'+(wave(x)+3)+'" rx="116" ry="24" fill="none" stroke="#6295ff" opacity=".35"/>'});
 // title
 const a=A(t,-.4,.7);o+='<g transform="translate('+X0+' 0)"><g transform="translate(-75 '+-205+') scale(1.18)">'+ICON.replace('<svg ','<svg width="128" height="128" ')+'</g><text x="0" y="22" text-anchor="middle" style="font-size:78px;font-weight:700;letter-spacing:-.02em">VirusMAPPER 2.0</text><text x="0" y="68" text-anchor="middle" class="s" style="font-size:25px">2019, first days in the lab.  2021, thesis and article.  2026, built again.</text></g>';
 // 1 reads: twins meet
 {const k=at(0),m=A(k,.9,3),x=S[0];o+=say(x+70,-120,'Your reads','Identical ones are grouped',near(0));
 reads.forEach((r,i)=>{const y=M(r.y,-150+Math.floor(i/2)*19,m)+(r.twin?M(9,0,m):0),X=x+M(r.x+(r.twin?60:0),-330,m);o+='<g opacity="'+(r.twin?M(.9,0,m):1)*near(0)+'">'+[...r.s].map((b,j)=>'<rect x="'+(X+j*16)+'" y="'+y+'" width="14" height="'+(r.twin?7:9)+'" rx="2" fill="'+col[b]+'"/>').join('')+'</g>'});
 o+='<text x="'+(x+70)+'" y="-22" style="font-size:42px;font-weight:700" opacity="'+near(0)+'">'+Math.round(M(4800,4097,m)).toLocaleString('en-US')+'</text><text class="s" x="'+(x+70)+'" y="8" opacity="'+near(0)+'">'+(m<.5?'reads':'different reads, of 4,800')+'</text>'}
 // 2 search
 {const x=S[1],k=near(1);o+='<g opacity="'+k+'">'+disk(x+210,20,92,'#5ac8fa')+disk(x+210,-32,92,'#5ac8fa')+disk(x+210,-84,92,'#5ac8fa');
 fly.forEach((f)=>{const p=(f.p+t*.38)%1,q=E(p),X=M(x-330,x+150,p),Y=-30+f.y*(1-q);o+='<rect x="'+X+'" y="'+Y+'" width="'+f.l+'" height="4" rx="2" fill="'+(f.c<.5?'#8fb4ff':'#5ac8fa')+'" opacity="'+Math.sin(p*3.14)+'"/>'});
 o+='</g>'+say(x-340,-190,'BLAST+ searches your database','On your computer. Nothing is sent away.',k)}
 // 3 depth, measured
 {const x=S[2],k=at(2),n=near(2);o+=say(x-470,-215,'Where the reads fall','Depth along two genomes of the demo sample',n)+'<g opacity="'+n+'">'+hill(D.v[1],x-430,60,860,170,A(k,-.2,2),'hill2')+hill(D.v[0],x-470,120,940,190,A(k,.4,2.6),'hill')+'<text class="s" x="'+(x+470)+'" y="-120" text-anchor="end" style="fill:#5ac8fa">Potato virus X</text><text class="s" x="'+(x+470)+'" y="112" text-anchor="end" style="fill:#dfeaff">Potato virus Y</text></g>'}
 // 4 answer: call, identity and flags together
 {const x=S[3],k=at(3);o+=say(x-330,-205,'A call you can check','Call, identity and flags, always together',near(3));
 D.v.forEach((r,i)=>{const q=A(k,-.2+i*.9,.8+i*.9),y=-140+i*112;o+='<g opacity="'+q*near(3)+'" transform="translate('+(x-330)+' '+(y+30*(1-q))+')"><rect width="660" height="98" rx="14" fill="#1e2533" stroke="#3a4a6c"/><text x="24" y="42" style="font-size:25px;font-weight:650">'+r.name+'</text><text class="s" x="24" y="72">'+r.ref+'</text><text x="310" y="58" style="font-size:20px;fill:#9dbeff;font-weight:600">Signal detected</text><text x="498" y="42" style="font-size:25px;font-weight:650">'+r.id.toFixed(1)+'%</text><text class="s" x="498" y="72">identity</text><text class="s" x="600" y="42">None</text><text class="s" x="600" y="72">flags</text></g>'})}
 // 5 report
 {const x=S[4],q=A(at(4),-.6,1);o+='<g opacity="'+near(4)+'"><g transform="translate('+(x+45)+' '+M(-60,-355,q)+') rotate('+M(7,1,q)+')"><rect x="-6" y="-6" width="462" height="649" rx="6" fill="#6295ff" opacity=".28" filter="url(#g)"/>'+PAGE+'</g></g>'+say(x-450,-110,'One report','PDF, tables and JSON',near(4))+say(x-450,-20,'Window or command line','Windows, Linux and macOS',near(4))}
 document.getElementById('s').innerHTML=o;
 document.getElementById('stage').style.opacity=1-back*.97;
 const e=A(t,36.8,38),F=['Reads','Search','Depth','Call','Report'];
 document.getElementById('end').innerHTML='<div style="opacity:'+e+';padding-top:'+M(150,130,e)+'px"><div style="width:120px;margin:0 auto 14px">'+ICON+'</div><h1>VirusMAPPER 2.0</h1><p style="margin-top:12px">Known plant viruses in your sequencing reads. Offline.</p><svg width="900" height="110" style="margin-top:34px;overflow:visible"><path d="M70 30H830" stroke="#6295ff" stroke-width="3"/><circle cx="'+(70+760*((t*.28)%1))+'" cy="30" r="6" fill="#fff"/>'+F.map((f,i)=>'<circle cx="'+(70+i*190)+'" cy="30" r="13" fill="#151a25" stroke="#94b43b" stroke-width="4"/><text x="'+(70+i*190)+'" y="76" text-anchor="middle" style="font-size:21px">'+f+'</text>').join('')+'</svg><p style="font-size:19px;margin-top:24px">Screening, not a diagnosis. Confirm every result with an independent assay.</p><p style="font-size:16px;margin-top:22px;opacity:.75">Born as a thesis at the Universidad Nacional de Colombia, Medellín</p></div>';
}
</script>`;
(async () => {
  const FPS = 20, END = 43, PAGES = 4, size = { viewport: { width: 1280, height: 720 } };
  fs.mkdirSync(out, { recursive: true });
  const work = fs.mkdtempSync(path.join(os.tmpdir(), "opening-"));
  const sheet = path.join(work, "opening.html");
  fs.writeFileSync(sheet, html);
  const browser = await chromium.launch();
  const shoot = async (jobs) => {
    const p = await browser.newPage(size);
    await p.goto(pathToFileURL(sheet).href);
    for (const [t, file] of jobs) { await p.evaluate((x) => draw(x), t); await p.screenshot({ path: file }); }
  };
  if (seconds.length) await shoot(seconds.map((t) => [Number(t), path.join(out, `still-${t}.png`)]));
  else {
    const all = [...Array(END * FPS)].map((_, i) => [i / FPS, path.join(work, String(i).padStart(4, "0") + ".png")]);
    await Promise.all([...Array(PAGES)].map((_, w) => shoot(all.filter((_job, i) => i % PAGES === w))));
    const input = ["-y", "-v", "error", "-framerate", String(FPS), "-i", path.join(work, "%04d.png")];
    execFileSync("ffmpeg", [...input, "-c:v", "libx264", "-crf", "19", "-pix_fmt", "yuv420p", "-movflags", "+faststart", path.join(out, "opening.mp4")]);
    execFileSync("ffmpeg", [...input, "-vf", "fps=10,scale=720:-1:flags=lanczos,split[a][b];[a]palettegen=max_colors=96:stats_mode=diff[p];[b][p]paletteuse=dither=none:diff_mode=rectangle", path.join(out, "opening.gif")]);
  }
  await browser.close();
  fs.rmSync(work, { recursive: true, force: true });
})();
