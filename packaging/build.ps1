# Exécuter depuis la racine des sources, sur un poste de construction équipé de Rust MSVC et Git.
$ErrorActionPreference = 'Stop'
if (!(Test-Path upstream)) {
    git clone https://github.com/natera-open-source/vep-rs upstream
    if ($LASTEXITCODE) { exit $LASTEXITCODE }
}
git -C upstream checkout --detach 74658a2065f9c7f8f21858d7d5abd7aa4c075daa
if ($LASTEXITCODE) { exit $LASTEXITCODE }
Push-Location upstream
try {
    cargo build --locked --release --no-default-features -p vep-cli -p vep-cache-builder --features vep-cache-builder/build --bin vep --bin vep-cache-builder
    if ($LASTEXITCODE) { exit $LASTEXITCODE }
} finally { Pop-Location }
New-Item kit/bin -ItemType Directory -Force | Out-Null
Copy-Item upstream/target/release/vep.exe,upstream/target/release/vep-cache-builder.exe kit/bin
Copy-Item upstream/LICENSE,upstream/NOTICE kit/bin
curl.exe -fLsS https://www.python.org/ftp/python/3.12.10/python-3.12.10-embed-amd64.zip -o python.zip
if ($LASTEXITCODE) { exit $LASTEXITCODE }
if ((Get-FileHash python.zip).Hash -ne '4acbed6dd1c744b0376e3b1cf57ce906f9dc9e95e68824584c8099a63025a3c3') { throw 'Archive Python inattendue' }
Expand-Archive python.zip kit/python -Force
Copy-Item *.py,*.cmd,README.md,examples -Destination kit -Recurse -Force
& ./kit/python/python.exe packaging/demo.py upstream kit/demo
if ($LASTEXITCODE) { exit $LASTEXITCODE }
& ./kit/python/python.exe -m unittest discover -s tests -v
if ($LASTEXITCODE) { exit $LASTEXITCODE }
& ./kit/vep-local.cmd
if ($LASTEXITCODE) { exit $LASTEXITCODE }
& ./kit/vep-local.cmd annotate --data kit/demo --vcf examples/trio.vcf --family examples/famille.tsv --out (Join-Path $env:TEMP ([guid]::NewGuid().ToString()))
if ($LASTEXITCODE) { exit $LASTEXITCODE }
