Source: juegcal4RT1vX2.f copied from a2-beamcontrol

Reads interactively:

NMR magnetic field BNMR

total MAMI electron beam energy ebeamm

output file for printed table

optional plot data file



Calculates a field correction factor BCORR from BNMR, and from that the equivalent uniform field B1.
Transforms detector coordinates into the radiator coordinate system.
For each detector element, the CERNLIB minimizer DMINFC is used to determine the electron path whose trajectory strikes the respective detector element.

From this, electron energies and then photon energies are calculated:
E_gamma = E_beam_MAMI - E_electron
Phenomenological corrections are then added, and the table is written. These corrections are on the order of +/-2 MeV


Converted into a Python program:
Note:
Numbering changed: Channel 0 has the highest E_e energy!

python3 tagger_calculate.py 1.02363 855.0 -o out.a -p out.b
out.b contains:
Channel E_electron E_gamma Correction Width



Correction is the value that was corrected by E_gamma.
