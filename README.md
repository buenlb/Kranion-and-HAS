HAS_for_Kranion

Hybrid Angular Spectrum (HAS) and Thermal Simulation for Transcranial Focused Ultrasound Treatment Planning

This software runs the Hybrid Angular Spectrum (HAS) acoustic wave propagation method and a thermal solver (Pennes Bioheat Equation) using treatment data exported from the Kranion platform. It enables patient-specific simulation of ultrasound propagation and temperature rise based on individual CT scans and treatment parameters.

Overview

The process begins with the FUSF_HAS_Prep.m script, which loads and preprocesses a parsed Kranion export file. Users can then simulate multiple treatment exports using the FUSF_HAS_Prep_loop.m script.

The full pipeline includes:

Loading and parsing patient-specific treatment data from Kranion export files

Segmenting the Insightec hemispherical transducer into 7 segments compatible with the HAS method

Computing the Rayleigh-Sommerfeld integral for each transducer segment

Saving the "ERFA" wavefield planes and associated tilt angles for use in HAS propagation

Generating a tissue acoustic property model (Modl file) from patient CT volumes using threshold-based segmentation

Running the 7-segment HAS acoustic simulation to compute 3D pressure fields

Estimating temperature rise using a finite difference time domain solver of the Pennes Bioheat Equation

Exporting simulated pressure and temperature fields in a Kranion-compatible format for visualization and analysis

Getting Started

Begin by running FUSF_HAS_Prep.m on your Kranion export file.

For batch processing, use FUSF_HAS_Prep_loop.m to iterate over multiple exports.

Workflow: Kranion to HAS

1. Import the treatment export into Kranion.

2. Filter the CT.

3. Work around a Kranion bug before saving:

   - Go to the Transducer menu.
   - Select the button that says "Transducer from Export".
   - Change it to "Transducer Info/generic transducer geometry.ini".
   - Change it back to "Transducer from Export" again.
   - Return to the File menu, click Save, and save the .krx file in the folder you want.

4. Run FUSF_HAS_Prep.m. When the file dialog opens, select the .krx file you just saved.

Authors

Taylor Webb, Zach Johnson, Dennis L. Parker, and Matthew Eames

Hybrid Angular Spectrum and Pennes' Bioheat code from Nick Todd and Douglas Christensen

July 16th, 2025
