'use strict';
// Alliance of Genome Resources header and footer, as on the Alliance SPELL and BLAST pages: the blue navigation
// bar, the masthead (Alliance logo, the MOD's logo, the page title, the data version) and the footer site map.
// Used by the landing page and every species page; base is the path to the site root ('' or '../').
// A crumb is a link (href), the current page (text) or, with menu ([{value, text}]) and onchange, a pull-down whose
// selected value is the crumb's value.

function allianceTheme({ base, title, crumbs, logo, homepage, release }) {
  const nav = document.createElement('nav');
  nav.id = 'alliance-nav';
  nav.setAttribute('aria-label', 'Alliance of Genome Resources');
  nav.innerHTML = `<div class="agr-wrap agr-nav-row">
    <a class="agr-nav-brand" href="https://www.alliancegenome.org">Alliance of Genome Resources</a>
    ${crumbs.map((c, i) => '<span class="agr-nav-sep">/</span>' + (c.href
    ? `<a class="agr-nav-crumb" href="${c.href}">${c.text}</a>`
    : c.menu ? `<select class="agr-nav-select" data-crumb="${i}" aria-label="${c.label || c.text}"></select>`
      : `<span class="agr-nav-current">${c.text}</span>`)).join('')}
    <a class="agr-nav-link" href="https://www.alliancegenome.org/contact-us">Contact Us</a></div>`;
  crumbs.forEach((c, i) => {
    const select = c.menu && nav.querySelector(`[data-crumb="${i}"]`);
    if (!select) return;
    for (const o of c.menu) select.append(new Option(o.text, o.value));
    select.value = c.value;
    select.onchange = () => c.onchange(select.value);
  });
  const masthead = document.createElement('div');
  masthead.id = 'masthead';
  masthead.innerHTML = `<div class="agr-wrap agr-masthead-row">
    <a href="https://www.alliancegenome.org"><img class="agr-logo" src="${base}static/img/alliance_logo_agr.png"
       alt="Alliance of Genome Resources" width="731" height="174"></a>
    ${logo ? `<a href="${homepage || '#'}" target="_blank" rel="noopener"><img class="mod-logo"
       src="${base}static/img/${logo}" alt="" width="163" height="182"></a>` : ''}
    <a class="agr-title" href="./">${title}</a>
    ${release ? `<div class="agr-dataversion"><span class="agr-dv-value">${release}</span>
       <span class="agr-dv-label">Alliance release</span></div>` : ''}</div>`;
  const footer = document.createElement('footer');
  footer.id = 'alliance-footer';
  footer.innerHTML = `<div class="agr-wrap agr-footer-row">
    <a class="agr-footer-logo" href="https://www.alliancegenome.org">
      <img src="${base}static/img/alliance_logo_light.png" alt="Alliance of Genome Resources"
        width="842" height="200"></a>
      <nav class="agr-sitemap" aria-label="Alliance of Genome Resources site map">
        <div class="agr-sitemap-group"><span class="agr-sitemap-h">Data and Tools</span><ul>
          <li><a href="https://www.alliancegenome.org/downloads">Downloads</a></li>
          <li><a href="https://www.alliancegenome.org/swagger-ui"
            target="_blank" rel="noopener">API</a></li>
          <li><a href="https://www.alliancegenome.org/bluegenes/alliancemine"
            target="_blank" rel="noopener">AllianceMine</a></li>
          <li><a href="https://www.alliancegenome.org/jbrowse2/"
            target="_blank" rel="noopener">JBrowse 2</a></li>
          <li><a href="https://www.alliancegenome.org/disease-portal">Disease Portal</a></li>
          <li><a href="https://www.alliancegenome.org/ontology/disease">Ontology Browser</a></li>
          <li><a href="https://www.alliancegenome.org/agr_simplemine.cgi"
            target="_blank" rel="noopener">SimpleMine</a></li>
          <li><a href="https://www.alliancegenome.org/submit-data">Submit Data</a></li>
          <li><a href="https://www.alliancegenome.org/textpresso">Textpresso</a></li>
          <li><a href="https://www.alliancegenome.org/blastservice">BLAST Service</a></li>
          <li><a href="https://www.alliancegenome.org/prototypes">Tools</a></li>
          <li><a href="https://www.alliancegenome.org/pavi"
            target="_blank" rel="noopener">Pavi</a></li>
        </ul></div>
        <div class="agr-sitemap-group"><span class="agr-sitemap-h">Members</span><ul>
          <li><a href="https://www.alliancegenome.org/members/flybase">FlyBase</a></li>
          <li><a href="https://www.alliancegenome.org/members/mgd">MGD</a></li>
          <li><a href="https://www.alliancegenome.org/members/rgd">RGD</a></li>
          <li><a href="https://www.alliancegenome.org/members/sgd">SGD</a></li>
          <li><a href="https://www.alliancegenome.org/members/wormbase">WormBase</a></li>
          <li><a href="https://www.alliancegenome.org/members/xenbase">Xenbase</a></li>
          <li><a href="https://www.alliancegenome.org/members/zfin">ZFIN</a></li>
          <li><a href="https://www.alliancegenome.org/members/goc">GOC</a></li>
        </ul></div>
        <div class="agr-sitemap-group"><span class="agr-sitemap-h">News</span><ul>
          <li><a href="https://www.alliancegenome.org/news">News / Events</a></li>
          <li><a href="https://www.alliancegenome.org/release-notes">Release Notes</a></li>
          <li><a href="https://www.alliancegenome.org/event-calendar">Event Calendar</a></li>
        </ul></div>
        <div class="agr-sitemap-group"><span class="agr-sitemap-h">About</span><ul>
          <li><a href="https://www.alliancegenome.org/about-us">About Us</a></li>
          <li><a href="https://www.alliancegenome.org/funding">Funding</a></li>
          <li><a href="https://www.alliancegenome.org/publications">Publications</a></li>
          <li><a href="https://www.alliancegenome.org/organization-and-governance">Organization</a></li>
          <li><a href="https://www.alliancegenome.org/privacy-warranty-licensing">Licensing, Privacy</a></li>
        </ul></div>
        <div class="agr-sitemap-group"><span class="agr-sitemap-h">Help</span><ul>
          <li><a href="https://www.alliancegenome.org/faq">FAQ</a></li>
          <li><a href="https://www.alliancegenome.org/glossary">Glossary</a></li>
          <li><a href="https://www.alliancegenome.org/tutorials">Tutorials</a></li>
          <li><a href="https://www.alliancegenome.org/help">User Docs</a></li>
        </ul></div>
        <div class="agr-sitemap-group"><span class="agr-sitemap-h">Community</span><ul>
          <li><a href="https://community.alliancegenome.org/categories"
            target="_blank" rel="noopener">Alliance Users</a></li>
          <li><a href="https://www.facebook.com/AllianceOfGenomeResources"
            target="_blank" rel="noopener">Facebook</a></li>
          <li><a href="https://genomic.social/@AllianceGenome"
            target="_blank" rel="noopener">Mastodon</a></li>
          <li><a href="https://bsky.app/profile/alliancegenome.bsky.social"
            target="_blank" rel="noopener">Bluesky</a></li>
          <li><a href="https://github.com/alliance-genome"
            target="_blank" rel="noopener">Github</a></li>
          <li><a href="https://www.alliancegenome.org/contact-us">Contact Us</a></li>
          <li><a href="https://www.alliancegenome.org/cite-us">Cite Us</a></li>
        </ul></div>
      </nav>
    </div>`;
  document.body.prepend(nav, masthead);
  document.body.append(footer);
  document.body.classList.add('theme-alliance');
}
