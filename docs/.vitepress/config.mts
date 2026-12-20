import { existsSync, readFileSync } from 'node:fs'
import { resolve } from 'node:path'
import { createLogger } from 'vite'
import { withMermaid } from 'vitepress-plugin-mermaid'

const viteLogger = createLogger()
const origInfo = viteLogger.info.bind(viteLogger)
viteLogger.info = (msg, options) => {
  if (msg.includes('optimized dependencies changed') && msg.includes('debug')) return
  origInfo(msg, options)
}

// formal's sidebar of the API pages (docs/api/_sidebar.json, written by `npm run docs:api`), when the API has been
// generated; its one group (the source directory, src/lib) is shown open, as "Modules"
const apiSidebarFile = resolve(__dirname, '../api/_sidebar.json')
const apiModules = existsSync(apiSidebarFile)
  ? JSON.parse(readFileSync(apiSidebarFile, 'utf-8')).flatMap((group: { items: unknown[] }) => group.items)
  : []

export default withMermaid({
  title: 'SELAH',
  description: 'Stage-wise Evolution Library for Accelerators and HPC: time-evolution operators for block-structured field solvers',
  base: '/SELAH/',
  // ford.md is the API generator's project file; _tables/ are the generated fragments the pages include
  srcExclude: ['ford.md', '**/_tables/**', 'examples/**', 'brand/**'],
  // dead links fail the build; SELAH_DOCS_DRAFT=1 tolerates them while a refactor is half done (never in CI)
  ignoreDeadLinks: process.env.SELAH_DOCS_DRAFT === '1',
  // VitePress 1.6 prefetches the page of every link in view through link.pathname, which the SVG links of the API's
  // Mermaid diagrams lack (a TypeError in production; fixed in VitePress 2, vuejs/vitepress#5442)
  router: { prefetchLinks: false },

  // the identity (Hamon in Tsuyukusa, docs/brand/): favicons by colour scheme with PNG fallbacks, the touch icon, the
  // theme colour; and the theme-aware videos of the verification pages (<video class="light-only"> / "dark-only").
  // VitePress does not add the base to head hrefs: they carry /SELAH/ explicitly.
  head: [
    ['link', { rel: 'icon', type: 'image/svg+xml', href: '/SELAH/favicon.svg', media: '(prefers-color-scheme: light)' }],
    ['link', { rel: 'icon', type: 'image/svg+xml', href: '/SELAH/favicon-dark.svg', media: '(prefers-color-scheme: dark)' }],
    ['link', { rel: 'icon', type: 'image/png', sizes: '32x32', href: '/SELAH/favicon-32.png' }],
    ['link', { rel: 'icon', type: 'image/png', sizes: '16x16', href: '/SELAH/favicon-16.png' }],
    ['link', { rel: 'apple-touch-icon', sizes: '180x180', href: '/SELAH/apple-touch-icon.png' }],
    ['meta', { name: 'theme-color', content: '#f3ede1', media: '(prefers-color-scheme: light)' }],
    ['meta', { name: 'theme-color', content: '#0e1116', media: '(prefers-color-scheme: dark)' }],
    ['style', {}, '.dark-only{display:none}.dark .dark-only{display:block}.dark .light-only{display:none}'],
  ],
  // the Open Graph card: the preview social sites and chats show for a link to these pages; the image,
  // docs/public/og.png, is made by scripts/og_card.py (and is also the GitHub social preview)
  transformHead({ pageData, siteData }) {
    const site = `https://szaghi.github.io${siteData.base}`
    const page = pageData.relativePath.replace(/(^|\/)index\.md$/, '$1').replace(/\.md$/, '.html')
    const title = pageData.title && pageData.title !== siteData.title ? `${pageData.title} | ${siteData.title}` : siteData.title
    return [
      ['meta', { property: 'og:type', content: 'website' }],
      ['meta', { property: 'og:site_name', content: siteData.title }],
      ['meta', { property: 'og:title', content: title }],
      ['meta', { property: 'og:description', content: pageData.description || siteData.description }],
      ['meta', { property: 'og:url', content: site + page }],
      ['meta', { property: 'og:image', content: `${site}og.png` }],
      ['meta', { property: 'og:image:width', content: '1280' }],
      ['meta', { property: 'og:image:height', content: '640' }],
      ['meta', { property: 'og:image:alt', content: `${siteData.title}: ${siteData.description}` }],
      ['meta', { name: 'twitter:card', content: 'summary_large_image' }],
    ]
  },

  markdown: {
    math: true,
    // code highlighting: GitHub's themes with the token colours that miss 4.5:1 on SELAH's code grounds deepened
    // (washi) or lifted (silver ink); written by docs/scripts/make_code_themes.py, audited by check_contrast.py
    theme: {
      light: (await import('./theme/code/selah-light.json')).default,
      dark: (await import('./theme/code/selah-dark.json')).default,
    },
    languages: ['fortran-free-form', 'fortran-fixed-form'],
    languageAlias: {
      fortran: 'fortran-free-form',
      f90: 'fortran-free-form',
      f03: 'fortran-free-form',
      f08: 'fortran-free-form',
    },
  },

  themeConfig: {
    logo: { light: '/logo-nav.svg', dark: '/logo-nav-dark.svg', alt: 'SELAH' },
    siteTitle: 'SELAH',
    nav: [
      { text: 'Start',        link: '/guide/' },
      { text: 'Tutorial',     link: '/tutorial/' },
      { text: 'Cookbook',     link: '/cookbook/' },
      { text: 'Reference',    link: '/reference/' },
      { text: 'V&V',          link: '/verification/' },
      { text: 'API',          link: '/api/' },
      { text: 'GitHub',       link: 'https://github.com/szaghi/SELAH' },
    ],

    // One sidebar for the whole site, in reading order (SETH's layout): it is also the chain of the Previous / Next
    // links at the foot of every page, so reading straight through goes start -> tutorial -> recipes -> reference ->
    // verification -> project. A collapsed group opens by itself on its own pages. `scripts/check_docs.py --walk`
    // follows the Next links of the built site and fails when the chain misses a page of this sidebar or repeats one.
    sidebar: {
      // the module pages written by formal (docs:build runs it first), with their own sidebar
      '/api/': [
        { text: 'API', items: [
          { text: 'Overview', link: '/api/' },
        ] },
        { text: 'Modules', items: apiModules },
      ],
      '/': [
        { text: 'Start here', items: [
          { text: 'About',        link: '/guide/' },
          { text: 'Installation', link: '/guide/installation' },
          { text: 'Quick start',  link: '/guide/quickstart' },
          { text: 'Gallery',      link: '/guide/gallery' },
          { text: 'Schemes',      link: '/guide/schemes' },
          { text: 'Concepts',     link: '/guide/concepts' },
          { text: 'License',      link: '/guide/license' },
        ] },
        { text: 'Tutorial', collapsed: false, items: [
          { text: 'Overview',             link: '/tutorial/' },
          { text: '1. A step by hand',    link: '/tutorial/01-by-hand' },
          { text: '2. The catalogue',     link: '/tutorial/02-catalogue' },
          { text: '3. A field and a box', link: '/tutorial/03-box' },
          { text: '4. The stepper',       link: '/tutorial/04-stepper' },
          { text: '5. Low-storage forms', link: '/tutorial/05-low-storage' },
          { text: '6. Splittings',        link: '/tutorial/06-splittings' },
          { text: '7. Masks',             link: '/tutorial/07-masks' },
          { text: '8. The flux register', link: '/tutorial/08-flux-register' },
          { text: '9. On the GPU',        link: '/tutorial/09-gpu' },
          { text: '10. Production',       link: '/tutorial/10-production' },
          { text: '11. Limiters',         link: '/tutorial/11-limiters' },
          { text: '12. Additive splitting', link: '/tutorial/12-additive' },
          { text: '13. Particles', link: '/tutorial/13-particles' },
          { text: '14. An absorbing layer', link: '/tutorial/14-decay' },
          { text: '15. The leapfrog', link: '/tutorial/15-leapfrog' },
          { text: '16. An IMEX pair', link: '/tutorial/16-imex' },
        ] },
        { text: 'Cookbook', collapsed: false, items: [
          { text: 'Overview',          link: '/cookbook/' },
          { text: 'Schemes',           link: '/cookbook/schemes' },
          { text: 'Storage',           link: '/cookbook/storage' },
          { text: 'Any rank',          link: '/cookbook/ranks' },
          { text: 'AMR',               link: '/cookbook/amr' },
          { text: 'Diagnostics',       link: '/cookbook/diagnostics' },
          { text: 'A stable step',     link: '/cookbook/stable-step' },
          { text: 'An adaptive step',  link: '/cookbook/adaptive-step' },
          { text: 'Dense output',  link: '/cookbook/dense-output' },
          { text: 'Events',  link: '/cookbook/events' },
          { text: 'Stiff terms',       link: '/cookbook/stiff' },
          { text: 'Diffusion with RKC', link: '/cookbook/diffusion-rkc' },
          { text: 'IMEX pairs',        link: '/cookbook/imex' },
          { text: 'Second-order systems', link: '/cookbook/second-order' },
          { text: 'Magnus schemes', link: '/cookbook/magnus' },
          { text: 'Limiters',          link: '/cookbook/limiters' },
          { text: 'Coefficient forms', link: '/cookbook/forms' },
          { text: 'A step of your own', link: '/cookbook/own-step' },
          { text: 'Splittings',        link: '/cookbook/splittings' },
          { text: 'Particles',         link: '/cookbook/particles' },
          { text: 'An absorbing layer', link: '/cookbook/absorbing-layer' },
          { text: 'Leapfrog checkpoint', link: '/cookbook/checkpoint' },
          { text: 'Porting from ADAM', link: '/cookbook/porting' },
          { text: 'Porting from FOODIE', link: '/cookbook/foodie' },
          { text: 'Performance',       link: '/cookbook/performance' },
        ] },
        { text: 'Reference', collapsed: false, items: [
          { text: 'Feature map', link: '/reference/' },
          { text: 'Schemes',     link: '/reference/schemes' },
          { text: 'Stepper',     link: '/reference/stepper' },
          { text: 'Step control', link: '/reference/step-control' },
          { text: 'Kernels',     link: '/reference/kernels' },
          { text: 'Composition', link: '/reference/composition' },
          { text: 'Particles',   link: '/reference/particles' },
          { text: 'Precision',   link: '/reference/precision' },
          { text: 'Performance', link: '/reference/performance' },
        ] },
        { text: 'V&V: Executive Ledger', collapsed: false, items: [
          { text: 'Executive Ledger',  link: '/verification/' },
          { text: 'Methodology & GCI', link: '/verification/methodology' },
          { text: 'Test programs',     link: '/verification/unit-tests' },
        ] },
        { text: 'V&V: AMOS Oracles', collapsed: false, items: [
          { text: 'Overview',                   link: '/verification/amos/' },
          { text: 'AM1 3-D PDE stages & GCI',   link: '/verification/amos/pde-stages' },
          { text: 'AM2 EM particle pushers',    link: '/verification/amos/pic-pushers' },
        ] },
        { text: 'V&V: Internal Suite', collapsed: true, items: [
          { text: 'Accuracy overview',              link: '/verification/accuracy/' },
          { text: 'A1 Order conditions',            link: '/verification/accuracy/order-conditions' },
          { text: 'A2 Orders on scalar ODEs',       link: '/verification/accuracy/scalar-orders' },
          { text: 'A3 Orders through the stepper',  link: '/verification/accuracy/stepper-orders' },
          { text: 'A4 Splittings',                  link: '/verification/accuracy/splittings' },
          { text: 'A5 Linear stability',            link: '/verification/accuracy/stability' },
          { text: 'A6 Additive splitting',          link: '/verification/accuracy/additive-splitting' },
          { text: 'A7 Particle sub-flows',          link: '/verification/accuracy/particle-flows' },
          { text: 'A8 Particle pushers',            link: '/verification/accuracy/pushers' },
          { text: 'A9 Leapfrog',                    link: '/verification/accuracy/leapfrog' },
          { text: 'A10 Magnus schemes',             link: '/verification/accuracy/magnus' },
          { text: 'A11 DIRK schemes',               link: '/verification/accuracy/dirk' },
          { text: 'A12 IMEX pairs',                 link: '/verification/accuracy/imex' },
          { text: 'A13 Runge–Kutta–Chebyshev',      link: '/verification/accuracy/rkc' },
          { text: 'A14 Fully implicit Runge–Kutta', link: '/verification/accuracy/firk' },
          { text: 'Properties overview',            link: '/verification/properties/' },
          { text: 'P1 Strong stability (TVD)',      link: '/verification/properties/ssp-tvd' },
          { text: 'P2 SSP coefficients',            link: '/verification/properties/ssp-coefficients' },
          { text: 'P3 Splitting energy',            link: '/verification/properties/splitting-energy' },
          { text: 'P4 Conservation',                link: '/verification/properties/conservation' },
          { text: 'P5 Exact decay',                 link: '/verification/properties/decay' },
          { text: 'P6 Leapfrog filter',             link: '/verification/properties/leapfrog' },
          { text: 'P7 Order reduction',             link: '/verification/properties/order-reduction' },
          { text: 'P8 Controller stability',        link: '/verification/properties/controller-stability' },
        ] },
        { text: 'V&V: Contracts & Regression', collapsed: true, items: [
          { text: 'Contracts overview',       link: '/verification/contracts/' },
          { text: 'C1 Equivalence with ADAM', link: '/verification/contracts/adam-equivalence' },
          { text: 'C2 Storage forms',         link: '/verification/contracts/forms' },
          { text: 'C3 Stage contract',        link: '/verification/contracts/stage-contract' },
          { text: 'C4 Golden regression',     link: '/verification/contracts/golden' },
          { text: 'C5 Device',                link: '/verification/contracts/device' },
          { text: 'C6 Mutation testing',      link: '/verification/contracts/mutation' },
          { text: 'C7 Precision',             link: '/verification/contracts/precision' },
          { text: 'C8 Companion states',      link: '/verification/contracts/companion' },
          { text: 'C9 Stage currents',        link: '/verification/contracts/stage-currents' },
          { text: 'Regression',               link: '/verification/regression' },
        ] },
        { text: 'Project', collapsed: true, items: [
          { text: 'Sources',      link: '/guide/sources' },
          { text: 'Contributing', link: '/guide/contributing' },
          { text: 'Changelog',    link: '/guide/changelog' },
        ] },
      ],
    },

    socialLinks: [
      { icon: 'github', link: 'https://github.com/szaghi/SELAH' },
    ],

    footer: {
      message: '<a href="/SELAH/guide/license">GPL-3.0-or-later, BSD-2-Clause, BSD-3-Clause or MIT</a>, at your choice',
      copyright: '© 2026 Stefano Zaghi',
    },

    search: { provider: 'local' },
  },

  mermaid: {},

  vite: {
    customLogger: viteLogger,
    esbuild: {
      target: 'es2022',
    },
    // Build with an explicit modern JS target so the docs compile regardless of
    // which mermaid/vitepress/esbuild versions npm resolves. Vite's default
    // es2020 target forces esbuild to down-level modern syntax (e.g. the
    // destructuring mermaid 11.16+ emits), which it refuses to do and the build
    // dies. es2022 needs no lowering and is within VitePress's browser floor.
    build: {
      target: 'es2022',
      // Two chunks pass Vite's 500 kB: the app chunk (about 650 kB: vitepress-plugin-mermaid imports mermaid's core
      // statically) and mermaid's lazily loaded cynefin renderer (about 690 kB). Splitting the app chunk with
      // manualChunks would fight VitePress's own chunking; the limit is raised over both, so a third large chunk
      // still warns.
      chunkSizeWarningLimit: 720,
    },
    // The dev server pre-bundles the dependencies with its own esbuild target (es2020), ignoring build.target:
    // without this, `vitepress dev` dies on the destructuring of mark.js and @vueuse. Bundling mermaid whole also
    // covers the CJS dependencies vitepress-plugin-mermaid does not list (fastdom, cytoscape-fcose), which leave
    // a white dev page otherwise.
    optimizeDeps: {
      include: ['mermaid', 'fastdom', 'cytoscape-fcose'],
      esbuildOptions: {
        target: 'es2022',
      },
    },
  },
})
