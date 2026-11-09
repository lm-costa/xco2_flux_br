# Apresentacao: comparacao original (todas as sondagens, MIP 16 modelos) x flag 1 + MIP sem 4 modelos
$root = "D:\R\xco2_flux_br"; $out = "$root\figs_flag1\comparacao_flag1_ref12.pptx"
$data = Import-Csv "$root\output\sens_flag1_ref12.csv"
function Get-Row($g, $v) { $data | Where-Object { $_.group -eq $g -and $_.variant -eq $v } | Select-Object -First 1 }
$ppt = New-Object -ComObject PowerPoint.Application
$pres = $ppt.Presentations.Add(0)
$pres.PageSetup.SlideWidth = 960; $pres.PageSetup.SlideHeight = 540
$blue = 0xD6782A; $dark = 0x333333   # BGR
function Add-Slide($title) {
  $s = $pres.Slides.Add($pres.Slides.Count + 1, 12)
  $t = $s.Shapes.AddTextbox(1, 30, 12, 900, 40); $t.TextFrame.TextRange.Text = $title
  $t.TextFrame.TextRange.Font.Size = 26; $t.TextFrame.TextRange.Font.Bold = 1; $t.TextFrame.TextRange.Font.Color.RGB = $dark; $s }
function Add-Label($s, $txt, $x, $y, $w) { $b = $s.Shapes.AddTextbox(1, $x, $y, $w, 24); $b.TextFrame.TextRange.Text = $txt
  $b.TextFrame.TextRange.Font.Size = 16; $b.TextFrame.TextRange.Font.Bold = 1; $b.TextFrame.TextRange.ParagraphFormat.Alignment = 2; $b.TextFrame.TextRange.Font.Color.RGB = $blue }
function Add-Pic($s, $f, $x, $y, $maxw, $maxh) {
  $p = $s.Shapes.AddPicture($f, 0, -1, $x, $y); $p.LockAspectRatio = -1
  $k = [Math]::Min($maxw / $p.Width, $maxh / $p.Height); $p.Width = $p.Width * $k
  $p.Left = $x + ($maxw - $p.Width) / 2; $p }
function Add-Note($s, $txt, $y) { $b = $s.Shapes.AddTextbox(1, 30, $y, 900, 30); $b.TextFrame.TextRange.Text = $txt; $b.TextFrame.TextRange.Font.Size = 14; $b.TextFrame.TextRange.Font.Color.RGB = $dark }

# 1. titulo
$s = $pres.Slides.Add(1, 12)
$t = $s.Shapes.AddTextbox(1, 60, 170, 840, 120); $t.TextFrame.TextRange.Text = "Delta-XCO2 flux estimate vs OCO-2 MIP`rAll soundings vs assimilation flag 1 only, MIP reference without 4 low-order models"
$t.TextFrame.TextRange.Font.Size = 30; $t.TextFrame.TextRange.Paragraphs(1).Font.Bold = 1; $t.TextFrame.TextRange.Paragraphs(2).Font.Size = 20; $t.TextFrame.TextRange.Font.Color.RGB = $dark
Add-Note $s "Response to D. Baker's comments. Brazil and biomes, 2015-2023." 330

# 2. o que muda
$s = Add-Slide "What was changed"
$b = $s.Shapes.AddTextbox(1, 40, 80, 880, 380)
$b.TextFrame.TextRange.Text = "Original: all OCO-2 soundings (assimilate_flag 0, 1, 2); reference = ensemble mean of the 16 MIP groups (LNLGIS).`rNew: only soundings with assimilate_flag = 1 (the ones the MIP inversions used).`rNew reference: mean of 12 groups, without CTE-FMI, CT, WOMBAT-GC and WOMBAT-TM5 (low-order models that cannot solve for the grid-scale pattern).`rEverything else unchanged: f_a = 0.05 (Amazon) / 0.18 (elsewhere) x 2, tau = 2 d, IS ensemble mean as background."
$b.TextFrame.TextRange.Font.Size = 20; $b.TextFrame.TextRange.Font.Color.RGB = $dark; $b.TextFrame.TextRange.ParagraphFormat.Bullet.Visible = -1; $b.TextFrame.TextRange.ParagraphFormat.SpaceAfter = 14

# 3. tabela Brasil
$s = Add-Slide "Brazil: summary of the four combinations"
$vars = @("todas | ref16", "flag 1 | ref16", "todas | ref12", "flag 1 | ref12"); $lab = @("All soundings, 16 groups (original)", "Flag 1, 16 groups", "All soundings, 12 groups", "Flag 1, 12 groups (new)")
$tb = $s.Shapes.AddTable(5, 4, 40, 90, 880, 250).Table
$h = @("Variant", "Annual r", "Mean diff. (est - MIP, Tg C/yr)", "Monthly r"); for ($c = 1; $c -le 4; $c++) { $tb.Cell(1, $c).Shape.TextFrame.TextRange.Text = $h[$c - 1] }
for ($i = 0; $i -lt 4; $i++) { $r = Get-Row "Brasil" $vars[$i]
  $tb.Cell($i + 2, 1).Shape.TextFrame.TextRange.Text = $lab[$i]; $tb.Cell($i + 2, 2).Shape.TextFrame.TextRange.Text = ("{0:N2}" -f [double]$r.r_ann)
  $tb.Cell($i + 2, 3).Shape.TextFrame.TextRange.Text = ("{0:+0;-0}" -f [double]$r.diff_ann); $tb.Cell($i + 2, 4).Shape.TextFrame.TextRange.Text = ("{0:N2}" -f [double]$r.r_mon) }
for ($i = 1; $i -le 5; $i++) { for ($c = 1; $c -le 4; $c++) { $tb.Cell($i, $c).Shape.TextFrame.TextRange.Font.Size = 18 } }
Add-Note $s "Flag 1 removes the positive bias (+107 to -63 Tg C/yr) and raises the monthly r; the annual r does not get worse. Dropping the 4 groups raises r slightly. (Reference recomputed from the individual groups; the 16-group mean matches EnsMean with r = 0.99.)" 380

# 4. tabela biomas
$s = Add-Slide "Biomes: all soundings/16 groups vs flag 1/12 groups"
$gr = @("Amazônia", "Caatinga", "Cerrado", "Mata Atlântica", "Pampa", "Pantanal"); $gn = @("Amazon", "Caatinga", "Cerrado", "Atlantic Forest", "Pampa", "Pantanal")
$tb = $s.Shapes.AddTable(7, 5, 40, 80, 880, 300).Table
$h = @("Biome", "Annual r (original)", "Annual r (new)", "Diff. original (Tg C/yr)", "Diff. new (Tg C/yr)"); for ($c = 1; $c -le 5; $c++) { $tb.Cell(1, $c).Shape.TextFrame.TextRange.Text = $h[$c - 1] }
for ($i = 0; $i -lt 6; $i++) { $a = Get-Row $gr[$i] "todas | ref16"; $n = Get-Row $gr[$i] "flag 1 | ref12"
  $tb.Cell($i + 2, 1).Shape.TextFrame.TextRange.Text = $gn[$i]; $tb.Cell($i + 2, 2).Shape.TextFrame.TextRange.Text = ("{0:N2}" -f [double]$a.r_ann); $tb.Cell($i + 2, 3).Shape.TextFrame.TextRange.Text = ("{0:N2}" -f [double]$n.r_ann)
  $tb.Cell($i + 2, 4).Shape.TextFrame.TextRange.Text = ("{0:+0;-0}" -f [double]$a.diff_ann); $tb.Cell($i + 2, 5).Shape.TextFrame.TextRange.Text = ("{0:+0;-0}" -f [double]$n.diff_ann) }
for ($i = 1; $i -le 7; $i++) { for ($c = 1; $c -le 5; $c++) { $tb.Cell($i, $c).Shape.TextFrame.TextRange.Font.Size = 17 } }
Add-Note $s "Cerrado and Atlantic Forest lose the large positive bias; Caatinga is now below the MIP. Nine annual values per biome." 400

# 5-6. figuras lado a lado
$pairs = @(@("Fig. 4: annual carbon balance", "flux_balance_year.png", "fig4_flux_balance_year_flag1_ref12.png"), @("Fig. 5: monthly mean flux", "flux_monthly.png", "fig5_flux_monthly_flag1_ref12.png"))
foreach ($p in $pairs) { $s = Add-Slide $p[0]
  Add-Label $s "Original: all soundings, 16 groups" 30 52 440; Add-Label $s "New: flag 1, 12 groups" 490 52 440
  $null = Add-Pic $s "$root\figs\$($p[1])" 30 78 440 450; $null = Add-Pic $s "$root\figs_flag1\$($p[2])" 490 78 440 450 }
# 7. Fig 6 empilhada
$s = Add-Slide "Fig. 6: latitudinal distribution of the annual flux"
Add-Label $s "Original: all soundings, 16 groups" 30 50 900; $null = Add-Pic $s "$root\figs\flux_latitudinal_profile.png" 180 72 600 205
Add-Label $s "New: flag 1, 12 groups" 30 280 900; $null = Add-Pic $s "$root\figs_flag1\fig6_flux_latitudinal_profile_flag1_ref12.png" 180 302 600 205

# 8. conclusoes
$s = Add-Slide "Take-aways"
$b = $s.Shapes.AddTextbox(1, 40, 80, 880, 400)
$b.TextFrame.TextRange.Text = "The positive bias comes from soundings not assimilated by the MIP (flag 0: +0.66 ppm vs -0.04 ppm). With flag 1 only, Brazil goes from +107 to -63 Tg C/yr relative to the MIP.`rAnnual correlation for Brazil is not degraded (0.59 to 0.63 with the 12-group reference); monthly r rises from 0.27 to 0.32.`rCerrado and Atlantic Forest biases disappear; Caatinga drops below the MIP; Pampa and Pantanal still have no skill.`rLatitudinal profile: the estimate is now below the MIP at 0-10S and 18-27S.`rDecision to discuss: use flag 1 (consistent with the MIP) and the 12-group reference as the default, or keep all soundings for coverage."
$b.TextFrame.TextRange.Font.Size = 20; $b.TextFrame.TextRange.Font.Color.RGB = $dark; $b.TextFrame.TextRange.ParagraphFormat.Bullet.Visible = -1; $b.TextFrame.TextRange.ParagraphFormat.SpaceAfter = 14

$pres.SaveAs($out); $pres.Close(); $ppt.Quit(); Write-Output "salvo $out"
