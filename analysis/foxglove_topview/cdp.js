// usage: node cdp.js shot out.png | eval "<js>"
const puppeteer = require('puppeteer-core');
(async () => {
  const b = await puppeteer.connect({browserURL: 'http://localhost:9333', defaultViewport: null});
  const pages = await b.pages();
  const p = pages.find(x => x.url().includes('8085'));
  const [cmd, arg] = process.argv.slice(2);
  if (cmd === 'shot') await p.screenshot({path: arg});
  if (cmd === 'eval') console.log(JSON.stringify(await p.evaluate(arg), null, 1));
  if (cmd === 'text') console.log(await p.evaluate(() => document.body.innerText.slice(0, 3000)));
  await b.disconnect();
})().catch(e => { console.error(e); process.exit(1); });
