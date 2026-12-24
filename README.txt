AUXETIC HELMET-LINER TEST SPECIMENS - ROUND 1
Dev Gupta & Soham Pattanayek

WHAT'S HERE
  R1-01 ... R1-09   The 9 re-entrant (auxetic) designs from the Taguchi L9 array
  CTRL_hexagonal    Conventional (non-auxetic) honeycomb control, density matched
                    to the average of the 9 re-entrant designs
  specimen_list.csv Parameters, relative density and estimated TPU mass per file
  specimen_preview.png  Front face of every specimen

  EPS foam control: not printed. Cut a 60 x 60 x 30 mm block from EPS sheet.

EVERY SPECIMEN
  60 x 60 x 30 mm pad, 1 mm solid face sheet on each 60 x 60 face.
  The honeycomb pattern shows on the two 60 x 30 side faces.

  TESTING: the impact / compression direction is through the 30 mm thickness
  (face sheet to face sheet). For the 33 degree oblique test, orient the pad so
  the slope of the anvil runs across the honeycomb pattern (in the plane of
  the pattern you can see), not along the straight channels.

PRINTING
  Files are already in print orientation: lying on a patterned side face,
  60 mm tall. Every wall prints straight up, so no supports are needed.
  - Material: TPU (95A recommended; 85A if you want softer)
  - 0.4 mm nozzle, 0.2 mm layers, slow (15-25 mm/s) for TPU
  - 100% infill so the walls are solid (they are thin, so this is quick)
  - Print at least 3 of each design (30 prints for Round 1)
  - Same filament spool and settings for every specimen
  - Weigh each print and compare with mass_g_TPU in the CSV (estimate uses
    1.21 g/cm3; check your spool's density)

TAGUCHI L9 LEVELS
  Re-entrant angle: 10, 25, 40 deg
  Wall thickness:   0.8, 1.2, 1.6 mm
  Cell width:       7.5, 10, 12 mm (8, 6 and 5 cells across the pad)

  Designs differ in density (about 20% to 50%), so compare them using
  per-mass results (specific energy absorption, J/g) as well as raw results.

CHANGING THE DESIGNS
  pip install trimesh shapely mapbox_earcut numpy matplotlib
  python make_specimens.py
  Edit the levels at the top of the script; every file is rebuilt.
