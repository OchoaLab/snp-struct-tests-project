# extra terminal steps to process powerpoint-derived figures

# 1) edit powerpoint, save
# 2) create PDF within powerpoint

# 3) automatic cropping of PDFs!
pdfcrop LFA.pdf
pdfcrop jackstraw-structure.pdf

# 4) inspect, if good then replace
mv LFA{-crop,}.pdf
mv jackstraw-structure{-crop,}.pdf
