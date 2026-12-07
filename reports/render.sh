#!/usr/bin/env bash
# Build the bilingual site: English at the root of _site, Russian under _site/ru.
# Each language is a Quarto profile; the Russian one renders to _site_ru and is
# merged in (a full render of one profile would wipe the other's pages).
set -euo pipefail
cd "$(dirname "$0")"
quarto render --profile en
quarto render --profile ru
rm -rf _site/ru
mv _site_ru/ru _site/ru
# one search index for both languages
python3 - <<'PY'
import json
en = json.load(open("_site/search.json"))
ru = json.load(open("_site_ru/search.json"))
json.dump(en + ru, open("_site/search.json", "w"), ensure_ascii=False)
PY
rm -rf _site_ru
