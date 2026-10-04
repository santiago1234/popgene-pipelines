# Gnomix code

Get the most up to date version

```bash
git clone https://github.com/AI-sandbox/gnomix.git
```

Last tested with upstream commit [`cd15f65`](https://github.com/AI-sandbox/gnomix/commit/cd15f65) (2026-10, Python 3.13).

## Notes on `bin`

- I changed this line from [gnomix](https://github.com/AI-sandbox/gnomix/blob/cd15f65/src/postprocess.py#L186) to this: ` "chm": chm` because if not it fails my chromosome names have the format `chr22`.
  **Still needed after every `git pull`.**
- ~~Also, I changed another line to `sample_file_name = os.path.join(root, sample.replace(".", "_").strip() + ".bed")`~~
  No longer needed: fixed upstream in [`ba4186a`](https://github.com/AI-sandbox/gnomix/commit/ba4186a).
- `configs/config_tracts.yaml`: `n_cores: 30` (local change; the pipeline uses `config/*.yaml` instead).
