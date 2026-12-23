# Pushing this repo from WSL

```bash
cd ~/rbif125/cho-thermal-excursion

git init
git add .
git commit -m "CHO thermal excursion RNA-seq pipeline"

gh repo create cho-thermal-excursion --public --source=. --remote=origin --push
gh repo view --web
```

The counts matrix in `data/raw/` is gitignored; `python code/load_data.py` re-downloads it
from GEO. Confirm nothing large is staged with:

```bash
git status --ignored --short data/raw
```
