const { chromium } = require('playwright');
(async () => {
  const b = await chromium.launch(); const p = await b.newPage({ viewport: { width: 2600, height: 1520 }, deviceScaleFactor: 2 });
  await p.goto('file://' + __dirname + '/Figure_literature_map.svg'); await p.waitForTimeout(300);
  await p.screenshot({ path: __dirname + '/Figure_literature_map.png' });
  await p.pdf({ path: __dirname + '/Figure_literature_map.pdf', width: '2600px', height: '1520px', printBackground: true });
  await b.close();
})();
