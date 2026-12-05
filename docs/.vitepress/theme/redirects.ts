// docs/.vitepress/theme/redirects.ts: moved pages of the docs, old site path -> new site path (relative to the site
// base, without .html), the scheme of ADAM's docs theme. GitHub Pages has no server redirects, so an old URL renders the
// 404 page and index.ts replaces it, client side, by the new location. Keep the entries: external links and bookmarks
// still point at the old locations.
// `python3 scripts/check_docs.py --redirects` fails when a key is still a page, a value is no page, or a page links to
// a key.

export const pageRedirects: Record<string, string> = {
  '/guide/api': '/api/',  // the hand-written API page, retired for the generated reference (its overview: docs/ford.md)
  // 2026-11-30 (issue #7, step 2.1): the reference pages left the guide for their own section, as in SETH
  // '/guide/schemes' was redirected to '/reference/schemes' until 2026-12-04: it is a page again, the families of the
  // schemes in the Start section, and it links the reference
  '/guide/stepper':     '/reference/stepper',
  '/guide/kernels':     '/reference/kernels',
  '/guide/composition': '/reference/composition',
  '/guide/particles':   '/reference/particles',
  '/guide/precision':   '/reference/precision',
  '/guide/performance': '/reference/performance',
}
