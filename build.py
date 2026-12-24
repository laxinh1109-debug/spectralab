from pathlib import Path
html=Path('index.html').read_text()
for f in ['core.js','app.js']:
    token=f'<script src="{f}"></script>'
    assert html.count(token)==1
    html=html.replace(token,'<script>'+Path(f).read_text()+'</script>')
Path('SpectraLab_v0.5.html').write_text(html)
