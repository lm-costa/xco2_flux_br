# Apresentacao: estimativa delta-XCO2 contra LNLGIS - IS (A), estimativa + IS contra LNLGIS (B) e contra LNLGIS (C), 3 conjuntos de modelos, flag 1 e flag 0 com peso 0,5
$root = "D:\R\xco2_flux_br"; $out = "$root\figs_lnlgis_minus_is\comparacao_lnlgis_minus_is.pptx"; $ci = [Globalization.CultureInfo]::InvariantCulture
$d1 = Import-Csv -Encoding UTF8 "$root\output\sens_lnlgis_minus_is.csv"; $d2 = Import-Csv -Encoding UTF8 "$root\output\sens_lnlgis_minus_is_w05.csv"
function Row($d, $g, $set, $case) { $d | Where-Object { $_.group -eq $g -and $_.set -eq $set -and $_.case -eq $case } | Select-Object -First 1 }
function F2($x) { ([double]$x).ToString("0.00", $ci) }
function F0($x) { $v = [math]::Round([double]$x); if ($v -gt 0) { "+$v" } else { "$v" } }
$ppt = New-Object -ComObject PowerPoint.Application
$pres = $ppt.Presentations.Add(0); $pres.PageSetup.SlideWidth = 960; $pres.PageSetup.SlideHeight = 540
$blue = 0xD6782A; $dark = 0x333333
function Add-Slide($title) { $s = $pres.Slides.Add($pres.Slides.Count + 1, 12)
  $t = $s.Shapes.AddTextbox(1, 30, 12, 900, 40); $t.TextFrame.TextRange.Text = $title; $t.TextFrame.TextRange.Font.Name = "Calibri"
  $t.TextFrame.TextRange.Font.Size = 28; $t.TextFrame.TextRange.Font.Bold = 1; $t.TextFrame.TextRange.Font.Color.RGB = $dark; $s }
function Add-Note($s, $txt, $y, $size = 15) { $b = $s.Shapes.AddTextbox(1, 30, $y, 900, 30); $b.TextFrame.WordWrap = -1; $b.TextFrame.TextRange.Text = $txt; $b.TextFrame.TextRange.Font.Name = "Calibri"; $b.TextFrame.TextRange.Font.Size = $size; $b.TextFrame.TextRange.Font.Color.RGB = $dark }
function Add-Bullets($s, $txt, $x, $y, $w, $size = 20) { $b = $s.Shapes.AddTextbox(1, $x, $y, $w, 380); $b.TextFrame.WordWrap = -1; $r = $b.TextFrame.TextRange; $r.Text = $txt; $r.Font.Name = "Calibri"; $r.Font.Size = $size; $r.Font.Color.RGB = $dark
  $r.ParagraphFormat.Bullet.Visible = -1; $r.ParagraphFormat.SpaceAfter = 12 }
function Add-Pic($s, $f, $x, $y, $maxw, $maxh) { $p = $s.Shapes.AddPicture($f, 0, -1, $x, $y); $p.LockAspectRatio = -1
  $k = [Math]::Min($maxw / $p.Width, $maxh / $p.Height); $p.Width = $p.Width * $k; $p.Left = $x + ($maxw - $p.Width) / 2; $p }
function Style-Table($tb, $nr, $nc, $size) { for ($i = 1; $i -le $nr; $i++) { for ($c = 1; $c -le $nc; $c++) { $r = $tb.Cell($i, $c).Shape.TextFrame.TextRange; $r.Font.Name = "Calibri"; $r.Font.Size = $size } } }

# 1 titulo
$s = $pres.Slides.Add(1, 12)
$t = $s.Shapes.AddTextbox(1, 60, 160, 840, 150); $t.TextFrame.WordWrap = -1; $t.TextFrame.TextRange.Text = "Are we measuring LNLGIS minus IS?`rDelta-XCO2 flux estimate compared with the net flux of the MIP, three model sets, two sounding selections"
$t.TextFrame.TextRange.Font.Name = "Calibri"; $t.TextFrame.TextRange.Font.Size = 32; $t.TextFrame.TextRange.Paragraphs(1).Font.Bold = 1; $t.TextFrame.TextRange.Paragraphs(2).Font.Size = 20; $t.TextFrame.TextRange.Font.Color.RGB = $dark
Add-Note $s "Brazil and biomes, 2015-2023" 340

# 2 hipotese e desenho
$s = Add-Slide "Hypothesis and design"
Add-Bullets $s ("Hypothesis: the OCO-2 minus IS-ensemble XCO2 difference responds to the flux that the OCO-2 data added to the IS prior, that is, LNLGIS - IS, not to the full LNLGIS flux.`rA: our estimate vs (LNLGIS - IS), computed group by group and then averaged (spread = between groups).`rB: our estimate + IS flux vs LNLGIS (consistency check: IS is on both sides).`rC: our estimate vs LNLGIS, as in the manuscript (reference for comparison).`rModel sets, used both in the IS background and in the reference: all 16 groups, the 12 groups of the base case, and 3 groups (CAMS, TM5-4DVAR, NISMON-CO2).`rSoundings: assimilate_flag 1 only, or flags 0 (weight 0.5), 1 and 2.") 40 75 880 19

# 3 Brasil flag 1
$s = Add-Slide "Brazil, flag 1 only"
$tb = $s.Shapes.AddTable(10, 6, 40, 70, 880, 360).Table
$h = @("Model set", "Case", "Annual r", "Mean diff. (Tg C/yr)", "Monthly r", "Seasonal r"); for ($c = 1; $c -le 6; $c++) { $tb.Cell(1, $c).Shape.TextFrame.TextRange.Text = $h[$c - 1] }
$setn = @{ all = "All groups"; g12 = "12 groups"; g3 = "3 groups" }; $casen = @{ C = "C: est vs LNLGIS"; A = "A: est vs LNLGIS-IS"; B = "B: est+IS vs LNLGIS" }
$i = 2; foreach ($st in "all", "g12", "g3") { foreach ($cs in "C", "A", "B") { $r = Row $d1 "Brasil" $st $cs
  $v = @($setn[$st], $casen[$cs], (F2 $r.r_ann), (F0 $r.diff_ann), (F2 $r.r_mon), (F2 $r.r_seas)); for ($c = 1; $c -le 6; $c++) { $tb.Cell($i, $c).Shape.TextFrame.TextRange.Text = $v[$c - 1] }; $i++ } }
Style-Table $tb 10 6 15
Add-Note $s "Against LNLGIS - IS, annual and monthly correlations rise (12 groups: annual 0.65 to 0.88, monthly 0.31 to 0.55). B is high because IS appears on both sides." 440 15

# 4 Brasil flag 0 peso 0,5
$s = Add-Slide "Brazil, flags 0 (weight 0.5), 1 and 2"
$tb = $s.Shapes.AddTable(10, 6, 40, 70, 880, 360).Table
for ($c = 1; $c -le 6; $c++) { $tb.Cell(1, $c).Shape.TextFrame.TextRange.Text = $h[$c - 1] }
$i = 2; foreach ($st in "all", "g12", "g3") { foreach ($cs in "C", "A", "B") { $r = Row $d2 "Brasil" $st $cs
  $v = @($setn[$st], $casen[$cs], (F2 $r.r_ann), (F0 $r.diff_ann), (F2 $r.r_mon), (F2 $r.r_seas)); for ($c = 1; $c -le 6; $c++) { $tb.Cell($i, $c).Shape.TextFrame.TextRange.Text = $v[$c - 1] }; $i++ } }
Style-Table $tb 10 6 15
Add-Note $s "Adding flag 0 moves the mean difference from negative to positive (-54 to +51 Tg C/yr with 12 groups; -77 to -2 with 3 groups), but monthly and seasonal correlations fall (A, 12 groups: monthly 0.55 to 0.38, seasonal 0.37 to 0.13)." 440 15

# 5 biomas, 12 grupos, flag 1: C -> A
$s = Add-Slide "Biomes, 12 groups, flag 1: LNLGIS (C) to LNLGIS - IS (A)"
$gr = @("Brasil", "Amaz$([char]0xF4)nia", "Caatinga", "Cerrado", "Mata Atl$([char]0xE2)ntica", "Pampa", "Pantanal"); $gn = @("Brazil", "Amazon", "Caatinga", "Cerrado", "Atlantic Forest", "Pampa", "Pantanal")
$tb = $s.Shapes.AddTable(8, 5, 40, 75, 880, 330).Table
$h2 = @("Region", "Annual r", "Mean diff. (Tg C/yr)", "Monthly r", "Seasonal amplitude ratio"); for ($c = 1; $c -le 5; $c++) { $tb.Cell(1, $c).Shape.TextFrame.TextRange.Text = $h2[$c - 1] }
for ($k = 0; $k -lt 7; $k++) { $c0 = Row $d1 $gr[$k] "g12" "C"; $a0 = Row $d1 $gr[$k] "g12" "A"
  $v = @($gn[$k], ((F2 $c0.r_ann) + "  >  " + (F2 $a0.r_ann)), ((F0 $c0.diff_ann) + "  >  " + (F0 $a0.diff_ann)), ((F2 $c0.r_mon) + "  >  " + (F2 $a0.r_mon)), ((F2 $c0.amp_ratio) + "  >  " + (F2 $a0.amp_ratio)))
  for ($c = 1; $c -le 5; $c++) { $tb.Cell($k + 2, $c).Shape.TextFrame.TextRange.Text = $v[$c - 1] } }
Style-Table $tb 8 5 16
Add-Note $s "Each cell shows C > A. The amplitude ratio is the range of the mean seasonal cycle of the estimate divided by that of the reference: it goes from about 0.3 to 1 or more in Brazil, Caatinga and Cerrado." 420 15

# 6-8 paineis resumo
$ov = @(@("Annual balance, Brazil: 12 cases", "overview_balance_year_brazil.png", "Blue: our estimate. Orange: reference (LNLGIS - IS in A, LNLGIS in B). Rows: model sets. Columns: A and B with flag 1, then A and B with flags 0+1+2."),
        @("Monthly flux, Brazil: 12 cases", "overview_monthly_brazil.png", "In B the strong seasonal cycle of the IS flux dominates both curves, so the high correlation is expected."),
        @("Latitudinal distribution, 2015-2023 mean", "overview_latitudinal.png", "The estimate underestimates the equatorial and northern peak in every case; the 3-group reference is the most extreme there."))
foreach ($o in $ov) { $s = Add-Slide $o[0]; $null = Add-Pic $s "$root\figs_lnlgis_minus_is\$($o[1])" 30 58 900 410; Add-Note $s $o[2] 472 14 }

# 9 figuras do caso A 12 grupos
$s = Add-Slide "Case A, 12 groups, flag 1: annual balance by region and latitude"
$null = Add-Pic $s "$root\figs_lnlgis_minus_is\g12\A\flux_balance_year.png" 30 58 440 450
$null = Add-Pic $s "$root\figs_lnlgis_minus_is\g12\A\flux_latitudinal_profile.png" 480 100 450 300

# 10 conclusoes
$s = Add-Slide "Take-aways"
Add-Bullets $s ("The estimate agrees better with LNLGIS - IS than with LNLGIS: with 12 groups and flag 1, Brazil annual r goes from 0.65 to 0.88 and monthly r from 0.31 to 0.55, and the seasonal amplitude matches the reference (ratio 1.4) instead of one third of it.`rThis supports the interpretation that the method measures the flux increment relative to the IS prior, but it does not prove it: the reference and the background come from the same models.`rA negative level offset remains with flag 1 (-54 to -77 Tg C/yr in Brazil); adding flag 0 with weight 0.5 overshoots it (+51 with 12 groups) and lowers the monthly and seasonal correlations.`rThe 3-group set is the weakest against LNLGIS - IS (seasonal r 0.11, Amazon -47 Tg C/yr) and its choice was made after seeing correlations, so it is exploratory.`rCase B (estimate + IS) reaches r near 0.9 mostly because IS is on both sides; it is a consistency check, not evidence.`rNext: decide with D. Baker which reference to show (LNLGIS or LNLGIS - IS) and how to handle the flag 0 soundings.") 40 70 880 17

$pres.SaveAs($out); $pres.Close(); $ppt.Quit(); Write-Output "salvo $out"
