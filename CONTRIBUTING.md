# Contributing

```bash
git clone https://github.com/infosave2007/regbh-bench.git
cd regbh-bench
pip install -e ".[dev]"
pytest -v
```
Run `regbh-bench report` if benchmark outputs change (`tests/test_docs_sync.py` verifies `README.md` parity).
