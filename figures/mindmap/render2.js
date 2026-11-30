const { chromium } = require('playwright');
(async () => {
  const b = await chromium.launch(); const p = await b.newPage({ viewport: { width: 2000, height: 1236 }, deviceScaleFactor: Number(process.argv[2] || 1) });
  await p.goto('file://' + __dirname + '/lds-literature-map.svg'); await p.waitForTimeout(400);
  await p.screenshot({ path: __dirname + '/' + (process.argv[3] || 'preview.png') });
  if (process.argv[4]) await p.pdf({ path: __dirname + '/lds-literature-map.pdf', width: '2000px', height: '1236px', printBackground: true });
  await b.close();
})();
