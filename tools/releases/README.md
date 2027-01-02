# What's New

One content file per published version. The site generator writes both languages, a permanent archive at the section root with a link to the latest story, and its own entries in the sitemap. Do not hand-edit those pages or retarget old evidence to a moving branch.

1. Copy `0.6.3.mjs` to `X.Y.Z.mjs` here. Set the matching version, release date and exact GitHub `publishedAt` (UTC; generates a 14-day home link, based on browser time), English/Chinese title, subtitle, intro, alt text and at least one story section (video or atlas). Use a single title that names the release's main product benefit.
2. Place only public assets under `whats-new/X.Y.Z/`. Supply artwork.file and share image. Optional sizes are [filename, pixel width] pairs. Use a transparent 28:25 composition, uncropped on phones. Positions use normalized coordinates on this image, not the social card. Optional focus selects one mobile target. Omit positions without an atlas.
3. Delete unused sections. For video, use a silent MP4 and poster with chapters starting at 0 in seconds. Credit prior work briefly. Keep the media inline.
4. For a paired atlas, preserve the official Projects.csv and Checks.csv (one record per line) and group keys. This renderer is for paired passing results only. It checks IDs, counts, platforms, run IDs, criteria, references, downloads and status. Use one on-demand still per selection. No GIFs or automatic video playback. Do not remove failures to fit this layout.
5. Write short, declarative highlights in everyday language. Explain what changed and why it matters. Keep numerical comparisons, solver details, prompts and run instructions off What's New. Show the complete verification chart and media directly in the story. No intermediate pages, attachments or calls to leave the story.

From the site root:

```sh
node tools/localize.mjs
node tools/whats-new.mjs
node tools/localize.mjs --check
node tools/whats-new.mjs --check
```

Preview from the site root using a local web server with byte-range support (e.g. `ruby -run -e httpd . -b 127.0.0.1 -p 8765` with WEBrick). Open `/whats-new/` and `/zh/whats-new/`. Test mobile navigation, chapters, model hotspots, single-image previews and direct fragments. Verify that the page remains readable without scripts and that the previous edition keeps its URL. No deployment step is included.
