#
#  << run SRAC : R1 PEACO + B1 (konfigurasi Test) >>
#  Referensi utama: resonansi PEACO, Sigma_tr dari spektrum B1 (IC16=2).
#  Dua kasus dalam satu job:
#    CEL1 : fixed source (PIJPEACO) -> membentuk MACROWRK 107 grup (tanpa collapse)
#    CEL2 : eigenvalue PIJ (IC2=0, IC12=1) memakai MACROWRK dari CEL1 -> k-inf PIJ
#  PERUBAHAN dari Test.ps1: (a) semua PDS = New File (agar TIDAK dihapus),
#  (b) tanpa collapse 16 grup, (c) IXMICR=1 (tulis MICREF), (d) tanpa 'rm -r PDS'.
#
$SRAC_DIR = "C:\SRACW\SRAC"
$LMN = "SRAC.exe"
$BRN = "u4cm6fp50bp16T"
$ODR = "$SRAC_DIR\smpl\outp"
$Case = "R1"
$PDSD = "$SRAC_DIR\tmp"

$PDS_DIR = "$PDSD\$Case"
mkdir "$ODR" -Force | Out-Null
mkdir "$PDS_DIR" -Force | Out-Null
mkdir "$PDS_DIR\UFAST" -Force | Out-Null
mkdir "$PDS_DIR\UTHERMAL" -Force | Out-Null
mkdir "$PDS_DIR\UMCROSS" -Force | Out-Null
mkdir "$PDS_DIR\MACROWRK" -Force | Out-Null
mkdir "$PDS_DIR\MACRO" -Force | Out-Null
mkdir "$PDS_DIR\FLUX" -Force | Out-Null
mkdir "$PDS_DIR\MICREF" -Force | Out-Null

$LM = "$SRAC_DIR/bin/$LMN"
$DATE = Get-Date -uformat "%Y.%m.%d.%H.%M.%S"
$WKDR = "$SRAC_DIR/SRACtmp.$Case.date $Date"
mkdir $WKDR | Out-Null

   $env:fu50 =  "$SRAC_DIR/lib/burnlibT/$BRN"
   $env:fu85 =  "$SRAC_DIR/lib/kintab.dat"
   $env:fu98 =  "$ODR/$CASE.SFT98.$DATE.SAMPLE"
   $env:fu99 =  "$ODR/$CASE.SFT99.$DATE.SAMPLE"
   $OUTLST   =  "$ODR/$CASE.SFT06.$DATE.SAMPLE"

cd $WKDR
$Input = @"
CEL1 : Case name (A4)
Fixed source, fine 107g MACROWRK (R1: PEACO, IC16=2)
1 1 1 1 2   1 4 3 -2 0   0 0 0 0 1   2 1 0 0 0 / SRAC CONTROL
1.000E-20 / Geometrical buckling for P1/B1 calculation
*- PDS files ------2---------3---------4---------5---------6---------7--
C:/SRACW/SRACLIB-EDF70/pds/pfast   Old  File
C:/SRACW/SRACLIB-EDF70/pds/pthml   O    F
C:/SRACW/SRACLIB-EDF70/pds/pmcrs   O    F
$PDS_DIR/UFAST      New  File
$PDS_DIR/UTHERMAL   N    F
$PDS_DIR/UMCROSS    N    F
$PDS_DIR/MACROWRK   N    F
$PDS_DIR/MACRO      N    F
$PDS_DIR/FLUX       N    F
$PDS_DIR/MICREF     N    F
************************************************************************
62 45  0 0 /  107 group, NO collapse
62(1)      /  fast 62 groups  (1.8554 eV cutoff)
45(1)      /  thermal 45 groups

***** Input for PIJ (Collision Probability Method), IGT=4 square pin cell
4 7 7 3 1   1 7 0 0 0   5 0 6 15 0   0 45 0         / Pij Control
0 50 50 5 5 5 -1  0.0001 0.00001 0.001 1.0 10. 0.5  /
1 1 1 2 3 3 3  /  R-region by T-region
3(1)           /  X-region by R-region
1 2 3          /  Material by R-region
0.0  0.238  0.336  0.412  0.476  0.528  0.580  0.6325    / RX
****** Input for material specification
3 / NMAT
FUELX01X  0 3  900.0  0.824    0.0  / 1 : UO2 fuel
XU050000  2 1  1.5122E-03      /1
XU080000  2 1  2.1477E-02      /2
XO060000  0 1  4.5945E-02      /3
CLADX02X  0 1  600.0  0.128    0.0  / 2 : cladding
XZRN0000  2 1  4.3107E-02      /1
MODEX03X  0 2  600.0  1.0      0.0  / 3 : moderator
XH01H000  0 1  4.4148E-02      /1
XO060000  0 1  2.2074E-02      /2
****** Input for PEACO option
0    / no plot
CEL2 : Case name (A4)
Eigenvalue PIJ, 107g, uses MACROWRK of CEL1 (7 R-regions)
1 0 0 1 0   0 0 0 0 0   0 1 0 0 1   2 1 0 0 0 / SRAC CONTROL
1.000E-20 / Geometrical buckling (k-inf)
***** Input for PIJ: NRR=7 (R-region = T-region), same geometry
4 7 7 7 1   1 7 0 0 0   5 0 6 15 0   0 45 0         / Pij Control
0 0 200 5 5 5 -1  0.0001 0.000001 0.001 1.0 10. 0.5  /
7(1)           /  X-region by R-region
1 1 1 2 3 3 3  /  Material by R-region
0.0  0.238  0.336  0.412  0.476  0.528  0.580  0.6325    / RX
****** Material specification: NISO=0 -> read from MACROWRK (CEL1)
3 / NMAT
FUELX01X  0 0  900.0  0.824    0.0  / 1 : UO2 fuel
CLADX02X  0 0  600.0  0.128    0.0  / 2 : cladding
MODEX03X  0 0  600.0  1.0      0.0  / 3 : moderator

"@

$Input | &"$LM" >> $OUTLST

cd "$SRAC_DIR"
rm -r "$WKDR"
# PDS TIDAK dihapus (MACROWRK, MICREF, UFAST, UTHERMAL, FLUX dibutuhkan)
Write-Host "Selesai. Output: $OUTLST ; PDS: $PDS_DIR"
