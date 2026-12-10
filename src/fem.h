// Structured-grid Q1 finite element solver for the 2D plane-strain
// piezoelectric section used by every case record.
//
// Convention (verified against the project reference fields):
//   eps_xx = ux_x, eps_yy = uy_y, gamma_xy = ux_y + uy_x
//   sigma_xx = lambda(eps_xx+eps_yy) + 2 mu eps_xx
//   sigma_yy = lambda(eps_xx+eps_yy) + 2 mu eps_yy + e_yy phi_y
//   sigma_xy = mu gamma_xy
//   D_x = -eps phi_x,  D_y = -eps phi_y + e_yy eps_yy
//   div sigma + f = 0,  div D = q
// BC: bottom ux=uy=phi=0; top phi = V with prescribed tractions on top;
// left/right prescribed tractions; sides electrically insulating (natural).
#pragma once

#include "project.h"
#include <vector>

namespace calib {

struct FemSolution {
    int nx = 0, ny = 0;
    std::vector<double> ux;  // node-major, index j*(nx+1)+i
    std::vector<double> uy;
    std::vector<double> phi;
    int iterations = 0;
    double residualNorm = 0.0;
    bool converged = false;
};

// Solve one case at excitation voltage V (loads/boundaries are taken from the
// matching CSV voltage rows). Returns nodal fields on the nx x ny cell grid.
FemSolution solvePiezo(const CaseData& c, const Material& m, int nx, int ny, double V);

// Footprint mean normal displacement in micrometres (1 normalized u unit = 4 um).
double footprintMeanUm(const FemSolution& s, const Footprint& f);

// Footprint edge-averaged tilt in um/mm. The recorded tilt equals the chord
// slope of the top trace across the footprint; conversion factor 4 um / 8 mm.
double footprintTilt(const FemSolution& s, const Footprint& f);

// Whole top-electrode line charge in nC/mm = integral of D_y over x in [0,1],
// with the project sign convention (outward normal positive => positive).
double electrodeCharge(const FemSolution& s, const Material& m);

// Bilinear interpolation of a nodal field at normalized (x,y).
double sampleField(const std::vector<double>& field, int nx, int ny, double x, double y);

}  // namespace calib
