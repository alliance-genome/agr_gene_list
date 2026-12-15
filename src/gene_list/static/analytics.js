'use strict';
// Alliance Google Analytics (GA4). Only the live Alliance site is counted: dev servers, stage and local runs are not.
(function () {
  const id = 'G-H3F65KGJDR';
  const host = location.hostname;
  if (!/(^|\.)alliancegenome\.org$/.test(host) || /(^|\.)stage\./.test(host)) return;
  window.dataLayer = window.dataLayer || [];
  window.gtag = function () { dataLayer.push(arguments); };
  gtag('js', new Date());
  gtag('config', id);
  const s = document.createElement('script');
  s.async = true;
  s.src = `https://www.googletagmanager.com/gtag/js?id=${id}`;
  document.head.append(s);
})();
