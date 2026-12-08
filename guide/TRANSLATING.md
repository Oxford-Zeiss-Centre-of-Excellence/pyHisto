# Translating the pyHisto guide

This file is for translators and is not part of the website (it is listed in
`exclude_docs` in `mkdocs.yml`).

## How translations are stored

The site uses [mkdocs-static-i18n](https://ultrabug.github.io/mkdocs-static-i18n/)
with the **suffix** layout. English is the default and has no suffix; a
translation sits **next to** the English page with the language code before
`.md`:

| Language | Code | Example file |
|---|---|---|
| English (default) | none | `start/install.md` |
| 繁體中文 | `zh-Hant` | `start/install.zh-Hant.md` |

Untranslated pages fall back to English automatically. The API reference
(`reference/api/`, `reference/legacy/`) is generated from the docstrings and
is **not** translated. Preview with `pixi run -e docs docs-serve`
(http://127.0.0.1:8765/pyHisto/) and pick the language in the header; check with
`pixi run -e docs docs-build` (strict, must pass) before opening a pull
request.

Menu titles come from each page's first `# Heading`. Section names
(*Getting started*, *Concepts*, ...) are translated with `nav_translations`
under the language in `mkdocs.yml`.

## Rules

1. **Keep filenames and links unchanged.** Link to `install.md`, not
   `install.zh-Hant.md`; the plugin picks the right language.
2. **Never translate code**: code blocks, CLI flags (`--n-per-slide`), file
   names (`calibration.json`), API names (`histo.stain.calibrate`), JSON keys
   (`background_per_slide`), stain names used as data (`PSR`, `FG`,
   `Residual`), terminal output and URLs.
3. **Keep the maths identical**: copy `$...$` and `$$...$$` blocks unchanged;
   translate only the words around them. Every formula matches the code.
4. **Keep image paths unchanged** (`../assets/img/figures/protocol_he.jpg`);
   translate only the alt text in `![…]`.
5. **Keep admonitions, tabs, cards and buttons** (`!!! tip`, `=== "Python"`,
   `{ .md-button }`) as they are; translate only their visible titles/text.
6. **Mermaid diagrams**: you may translate the text inside the boxes; keep the
   node IDs, arrows and `classDef` lines unchanged.
7. **Terminology (zh-Hant)**: Traditional characters, Taiwan/Hong Kong
   scientific usage: 染色向量 (stain vector), 校準 (calibration),
   色彩去卷積 (colour deconvolution), 光密度 (optical density), 膠原蛋白
   (collagen), 組織 (tissue), 切片 (slide/section), 比例尺 (scale bar),
   品質控制／QC, 白色基準 (white level), 無資料區域 (no-data), 穩健球面中位數
   (robust spherical median). Natural sentences, not word-for-word.
8. **Do not add new material.** If something is missing, change the English
   page first; then update the translation in the same or a follow-up pull
   request and mention the English commit you translated from.
