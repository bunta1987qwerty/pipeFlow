#pragma once

struct ProfileThickness {
    double delta99_over_c;
    double delta3_over_c;
    double h32;
};

// Quartic Pohlhausen profile, matched to the supplied laminar H12.
ProfileThickness laminar_profile_thickness(double theta, double h12);
// Power-law profile, matched to the supplied turbulent H12.
ProfileThickness turbulent_profile_thickness(double theta, double h12);
