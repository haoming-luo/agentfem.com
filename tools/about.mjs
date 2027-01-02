// Generated with the two homepages. Each edition works without JavaScript.
import {navigation} from './navigation.mjs';
const origin='https://agentfem.com', profile='https://github.com/haoming-luo';
const lab='https://lab.haoming-luo.com/', report='https://doi.org/10.5281/zenodo.22847132';
const link=(href,text)=>`<a href="${href}" target="_blank" rel="noopener">${text}<img src="/icons/ArrowUpRight.svg" width="15" height="15" alt=""></a>`;
export function aboutPage(zh,home){
 const t=(en,cn)=>zh?cn:en;
 const local=t('/','/zh/'),url=origin+local+'about/';
 const {header,footer}=navigation(zh,'about',home);
 const title=t('About AgentFEM — Haoming Luo (罗昊鸣)','关于 AgentFEM｜项目发起人罗昊鸣（Haoming Luo）');
 const who=t('Haoming Luo (罗昊鸣)','罗昊鸣（Haoming Luo）');
 const intro=t('AgentFEM is open-source, AI-native finite element software. Haoming Luo (罗昊鸣) started the project and released it on GitHub in July 2026.',
  'AgentFEM 是一款 AI 原生有限元仿真软件，由罗昊鸣（Haoming Luo）发起，2026 年 7 月在 GitHub 上开源。');
 const identity='<a href="#haoming-luo">'+who+'</a>';
 const summary=zh?intro.replace('由'+who+'发起，','<span>由'+identity+'发起，</span>').replace('仿真软件，','<span>仿真软件，</span>'):intro.replace(who,identity).replace('AI-native','<span>AI-native</span>');
 const fields=t(['Computational mechanics','Condensed matter physics','Artificial intelligence','Financial technology'],
  ['计算力学','凝聚态物理学','人工智能','金融科技']);
 const software=JSON.parse(home.match(/<script type="application\/ld\+json">(.+?)<\/script>/)[1]);
 const author={'@type':'Person','@id':software.creator['@id'],name:'Haoming Luo',alternateName:'罗昊鸣',
  honorificSuffix:'PhD',knowsAbout:fields,
  givenName:'Haoming',familyName:'Luo',url:origin+'/about/#haoming-luo',sameAs:[profile],subjectOf:{'@id':url+'#page'}};
 const graph={'@context':'https://schema.org','@graph':[
  {'@type':'AboutPage','@id':url+'#page',url,name:title,inLanguage:t('en','zh-Hans'),description:intro,
   mainEntity:{'@id':software['@id']},about:[{'@id':software['@id']},{'@id':author['@id']}]},
  software,author
 ]};
 const cover=origin+t('/share-en.jpg','/share-zh.jpg');
 return `<!doctype html>
<html lang="${t('en','zh-Hans')}"><head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>${title}</title>
<meta name="description" content="${intro}">
<link rel="canonical" href="${url}">
<link rel="alternate" hreflang="en" href="${origin}/about/">
<link rel="alternate" hreflang="zh-Hans" href="${origin}/zh/about/">
<link rel="alternate" hreflang="x-default" href="${origin}/about/">
<meta name="theme-color" content="#06090e">
<meta property="og:type" content="website">
<meta property="og:site_name" content="AgentFEM">
<meta property="og:title" content="${title}">
<meta property="og:description" content="${intro}">
<meta property="og:url" content="${url}">
<meta property="og:locale" content="${t('en_US','zh_CN')}">
<meta property="og:locale:alternate" content="${t('zh_CN','en_US')}">
<meta property="og:image" content="${cover}">
<meta name="twitter:card" content="summary_large_image">
<script type="application/ld+json">${JSON.stringify(graph)}</script>
<link rel="stylesheet" href="/site.css?v=nav-8">
<link rel="stylesheet" href="/navigation.css?v=2">
<link rel="stylesheet" href="/about/about.css">
<script type="module" src="/navigation.js?v=2"></script>
<script type="module" src="/about/about.js"></script>
</head><body>
<a class="skip" href="#content">${t('Skip to content','跳到正文')}</a>
${header(t('/zh/about/','/about/'))}
<main id="content">
<div class="wide">
<section class="intro">
<div class="lede">
<h1>${t('About AgentFEM','关于 AgentFEM')}</h1>
<p id="summary">${summary}</p>
<button hidden id="copy" data-ok="${t('Copied','已复制')}" data-fail="${t('Text selected. Copy manually.','已选中，请手动复制')}"><svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.65" aria-hidden="true"><rect x="8" y="8" width="13" height="13" rx="3"/><path d="M15 8V6a3 3 0 0 0-3-3H6a3 3 0 0 0-3 3v6a3 3 0 0 0 3 3h2"/></svg><span aria-live="polite">${t('Copy project overview','复制项目简介')}</span></button>
</div>
<figure><img src="/about/knot.webp" srcset="/about/knot-1008.webp 1008w, /about/knot.webp 2016w" sizes="(max-width:760px) min(92vw, 450px), 47vw" width="2016" height="1680" fetchpriority="high" alt="${t('A continuous mesh in the shape of a trefoil knot','一张连续的曲面网格，绕成三叶结')}"></figure>
</section>
<section class="chapter" id="origins">
<h2>${t('Why We Started','项目缘起')}</h2>
<div>
<p>${t('Scientific knowledge belongs to everyone. The tools to put it to use shouldn’t be monopolized by a handful of software companies. That’s why we made AgentFEM free and open source.',
 '科学知识是全人类的共同财富。运用这些知识的工具，不该由少数几家软件公司垄断。这是我们把 AgentFEM 免费开源的初衷。')}</p>
<p>${t('Our hope for AI is that anyone who benefits from an invention might also have a hand in the next one.',
 '我们期待 AI 让每一个享受科技成果的人，也有机会成为发明者。')}</p>
<blockquote><strong>${t('“We live in an age when people of imagination are discovering they have the power they once only dreamed of, and can use it to change the world.”',
 '“今天正处于这样一个时代：充满幻想的人们，发现他们获得了曾经梦寐以求的力量，并且可以利用这个力量来改造世界。”')}</strong></blockquote>
</div></section>
<section class="chapter" id="physical-ai">
<h2>${t('Physical AI','物理 AI')}</h2>
<div>
<p>${t('With AgentFEM, AI agents can build and run finite element models, and the simulation results can in turn help train AI. From world models to embodied intelligence, we believe AgentFEM has a place in the coming age of physical AI.',
 '在 AgentFEM 中，AI 可以参与有限元建模与计算，仿真结果又可以用来训练 AI。无论是世界模型还是具身智能，AgentFEM 都将在未来的物理 AI 时代占有一席之地。')}</p>
<div class="paths"><a href="${local}research/">${t('Research','前沿研究')}</a>${link(lab,t('AgentFEM Lab','仿真实验室'))}<a href="${local}benchmarks/">${t('Benchmarks','验证案例')}</a></div>
</div></section>
<section class="chapter" id="haoming-luo">
<h2 class="name">${t('Haoming Luo <span lang="zh-Hans">罗昊鸣</span>','罗昊鸣 <span lang="en">Haoming Luo</span>')}</h2>
<div>
<p>${t('Haoming Luo, PhD, founded AgentFEM. His work spans computational mechanics, condensed matter physics, artificial intelligence and financial technology.',
 '罗昊鸣博士是 AgentFEM 的发起人，研究领域横跨计算力学、凝聚态物理学、人工智能与金融科技。')}</p>
<p>${t('He studied and conducted research at Northwestern Polytechnical University in China and at École Polytechnique and INSA Lyon in France.',
 '他曾在中国的西北工业大学、法国的巴黎综合理工学院（École Polytechnique）和里昂国立应用科学学院（INSA Lyon）学习和从事研究。')}</p>
<div class="paths">${link(profile,'GitHub')}${link(report,t('Technical report','技术报告'))}${link(profile+'/agentfem/discussions',t('Community','社区讨论'))}</div>
</div></section>
</div></main>
${footer}
</body></html>
`;
}
