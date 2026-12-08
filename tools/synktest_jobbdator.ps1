# Synktest jobbdator: installerar/uppdaterar testskillen synktest från GitHub-repot fem-tools,
# kontrollerar vilken version som ligger på datorn och laddar upp en kort rapport som kommentar på PR #12.
# Rapporten innehåller bara versioner (Windows, git, gh, Claude Code, synktest), inga namn eller sökvägar.
# Kör i PowerShell:  powershell -ExecutionPolicy Bypass -File .\synktest_jobbdator.ps1
# Kör samma skript igen efter v2 för att se att uppdateringen kommer fram.

$repo = 'marcuslundh-gif/fem-tools'
$pr   = 12
$r = [ordered]@{}
$r['Datum'] = (Get-Date).ToString('yyyy-MM-dd HH:mm')
$r['Windows'] = [System.Environment]::OSVersion.Version.ToString()

function Ver($cmd) {
  if (Get-Command $cmd -ErrorAction SilentlyContinue) { ((& $cmd --version 2>&1) | Select-Object -First 1).ToString().Trim() } else { 'saknas' }
}
$local = Join-Path $HOME '.local\bin'
if ((Test-Path (Join-Path $local 'claude.exe')) -and -not (Get-Command claude -ErrorAction SilentlyContinue)) { $env:Path = "$local;$env:Path" }
$r['git']    = Ver git
$r['gh']     = Ver gh
$r['claude'] = Ver claude

# 0. Når datorn GitHub? (fungerar utan inloggning, repot är publikt)
try {
  $raw = Invoke-WebRequest -UseBasicParsing "https://raw.githubusercontent.com/$repo/main/plugins/synktest/skills/synktest/SKILL.md"
  $r['GitHub main'] = (($raw.Content -split "`n") | Where-Object { $_ -match 'SYNKTEST-VERSION' }) -join ''
} catch { $r['GitHub main'] = 'når inte GitHub: ' + $_.Exception.Message }

if ($r['claude'] -eq 'saknas') {
  Write-Host 'Claude Code (claude) saknas, så bara GitHub-kontrollen körs.' -ForegroundColor Yellow
} else {
# 1. Installera första gången, annars hämta senaste från GitHub
$mlist = (claude plugin marketplace list 2>&1 | Out-String)
if ($mlist -match 'fem-tools') {
  $r['Steg'] = 'uppdatera'
  $out = (claude plugin marketplace update fem-tools 2>&1 | Out-String) + (claude plugin update synktest@fem-tools 2>&1 | Out-String)
} else {
  $r['Steg'] = 'installera'
  $out = (claude plugin install synktest --marketplace $repo 2>&1 | Out-String)
}
$r['Claude-utskrift'] = (($out -split "`n") | Where-Object { $_ -match 'Success|Error|error|fel|blocked|policy|Updated|up to date|installed' } | Select-Object -First 4) -join ' | '

# 2. Vilken version ligger på disk
$plist = (claude plugin list 2>&1 | Out-String)
$r['plugin list'] = if ($plist -match '(?s)synktest@fem-tools.*?Version:\s*(\S+).*?Status:\s*([^\r\n]+)') { "Version $($Matches[1]), $($Matches[2].Trim())" } else { 'synktest finns inte i listan' }
$skill = Get-ChildItem "$HOME\.claude\plugins" -Recurse -Filter SKILL.md -ErrorAction SilentlyContinue |
  Where-Object { $_.FullName -match 'synktest' } | Sort-Object LastWriteTime -Descending | Select-Object -First 1
$r['SKILL.md'] = if ($skill) { (Select-String -Path $skill.FullName -Pattern 'SYNKTEST-VERSION').Line } else { 'hittades inte' }

# 3. Laddar Claude skillen? (en kort fråga, valfri)
try {
  $svar = (claude -p 'Använd skillen synktest och svara bara med versionsraden.' 2>&1 | Out-String).Trim()
  $r['Claude svarar'] = ($svar -split "`n" | Select-Object -First 2) -join ' '
} catch { $r['Claude svarar'] = 'kunde inte köras' }
}

# 4. Rapport
$text = "**Synktest jobbdator**`n`n| Fält | Värde |`n| :--- | :--- |`n" + (($r.GetEnumerator() | ForEach-Object { "| $($_.Key) | $($_.Value -replace '\|','/') |" }) -join "`n")
Write-Host $text

$uppladdad = $false
if ($r['gh'] -ne 'saknas') {
  gh auth status 2>$null | Out-Null
  if ($LASTEXITCODE -eq 0) {
    gh api "repos/$repo/issues/$pr/comments" -f body="$text" --jq .html_url
    if ($LASTEXITCODE -eq 0) { $uppladdad = $true; Write-Host 'Rapporten ligger som kommentar på PR #12.' -ForegroundColor Green }
  } else { Write-Host 'gh är inte inloggad (gh auth login).' -ForegroundColor Yellow }
}
if (-not $uppladdad) {
  $text | Set-Clipboard
  Write-Host 'Inte uppladdad. Rapporten ligger i urklipp: klistra in den i Claude-tråden.' -ForegroundColor Yellow
}
