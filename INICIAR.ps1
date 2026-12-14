$ErrorActionPreference = 'Stop'
Set-Location -LiteralPath $PSScriptRoot
function Run-Docker([string[]]$Params) {
  & docker @Params
  if ($LASTEXITCODE -ne 0) { throw "Docker falhou (codigo $LASTEXITCODE)." }
}
function Get-Port {
  foreach ($p in 10081..10180) {
    $listener = $null
    try { $listener = [System.Net.Sockets.TcpListener]::new([System.Net.IPAddress]::Loopback, $p); $listener.Start(); return $p }
    catch {} finally { if ($listener) { $listener.Stop() } }
  }
  throw 'Sem porta livre na faixa 10081-10180.'
}
if (-not (Get-Command docker -ErrorAction SilentlyContinue)) { throw 'Instale e abra Docker Desktop (containers Linux).' }
Run-Docker @('info','--format','{{.OSType}}')
$os = (& docker info --format '{{.OSType}}').Trim(); if ($os -ne 'linux') { throw 'Ative containers Linux no Docker Desktop.' }
Run-Docker @('compose','version')
$envFile = Join-Path $PSScriptRoot '.env'
if (-not (Test-Path -LiteralPath $envFile)) {
  if (Test-Path -LiteralPath '.installation-id') { throw 'Identidade existente: restaure o arquivo .env original. Nenhum volume foi alterado.' }
  $id = 'mitoscope_' + [guid]::NewGuid().ToString('N').Substring(0,12)
  $port = Get-Port
  @("COMPOSE_PROJECT_NAME=$id", "MITOSCOPE_PORT=$port") | Set-Content -LiteralPath $envFile -Encoding ASCII
  $id | Set-Content -LiteralPath '.installation-id' -Encoding ASCII
}
if (-not (Test-Path -LiteralPath '.installation-id')) { throw 'Marcador de identidade ausente; restaure .installation-id desta instalacao.' }
$lines = Get-Content -LiteralPath $envFile
$idLine = @($lines | Where-Object { $_ -match '^COMPOSE_PROJECT_NAME=mitoscope_[a-f0-9]{12}$' })
$portLine = @($lines | Where-Object { $_ -match '^MITOSCOPE_PORT=\d+$' })
if ($idLine.Count -ne 1 -or $portLine.Count -ne 1) { throw 'Arquivo .env invalido.' }
$id = $idLine[0].Split('=')[1]; $port = [int]$portLine[0].Split('=')[1]
if ((Test-Path '.installation-id') -and ((Get-Content '.installation-id').Trim() -ne $id)) { throw 'Identidade divergente. Restaure o .env original.' }
$env:COMPOSE_PROJECT_NAME=$id; $env:MITOSCOPE_PORT="$port"
function Start-Mito {
  Run-Docker @('compose','-p',$id,'up','-d','--build')
  $url = "http://127.0.0.1:$port"
  for ($i=0; $i -lt 120; $i++) {
    try { $h=Invoke-RestMethod -Uri "$url/api/health" -TimeoutSec 3; if ($h.api -eq 'ready' -and $h.worker -eq 'ready') { Start-Process $url; return } } catch {}
    Start-Sleep -Seconds 2
  }
  Run-Docker @('compose','-p',$id,'ps'); throw 'Servicos nao ficaram prontos. Consulte diagnostico.'
}
while ($true) {
  Write-Host "`nMitoScope V1.0 RC1 | $id | localhost:$port"
  Write-Host '1 Iniciar  2 Parar  3 Reiniciar  4 Diagnostico  0 Sair'
  switch (Read-Host 'Opcao') {
    '1' { Start-Mito }
    '2' { Run-Docker @('compose','-p',$id,'stop') }
    '3' { Run-Docker @('compose','-p',$id,'stop'); Start-Mito }
    '4' { Run-Docker @('compose','-p',$id,'ps'); Run-Docker @('compose','-p',$id,'logs','--tail','100') }
    '0' { return }
    default { Write-Host 'Opcao invalida.' }
  }
}
