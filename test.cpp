#include <iostream>
#include <vector>
#include <cmath>
#include <limits>
#include <iomanip>

// physical constants
const double m = 1.0;
const double k = 10.0;
const double omega = std::sqrt(k/m);

// simulation settings
const double T = 10.0;           // total time
const double x0 = 1.0; 
const double v0 = 0.0; 
const double E0 = 0.5*k*x0*x0;
const double CRASH_FACTOR = 1e3; // crash if E > CRASH_FACTOR * E0

// integrate one trajectory, return max relative energy error (%) or NAN if crash
double simulateEuler(double dt) {
    int N = int(T/dt);
    double x = x0, v = v0, E = E0;
    double maxRelErr = 0.0;

    for(int i=0; i<N; ++i){
        double a = -k/m * x;
        v += dt*a;
        x += dt*v;
        E = 0.5*m*v*v + 0.5*k*x*x;
        if(E > CRASH_FACTOR * E0) return std::numeric_limits<double>::quiet_NaN();
        double relErr = std::fabs(E - E0)/E0;
        if(relErr > maxRelErr) maxRelErr = relErr;
    }
    return maxRelErr * 100.0; // convert to percent
}

double simulateRK2(double dt) {
    int N = int(T/dt);
    double x = x0, v = v0, E = E0;
    double maxRelErr = 0.0;

    for(int i=0; i<N; ++i){
        // k1
        double a1 = -k/m * x;
        double k1x = v, k1v = a1;
        // midpoint
        double xm = x + 0.5*dt*k1x;
        double vm = v + 0.5*dt*k1v;
        // k2
        double a2 = -k/m * xm;
        double k2x = vm, k2v = a2;
        // step
        x += dt * k2x;
        v += dt * k2v;
        E = 0.5*m*v*v + 0.5*k*x*x;
        if(E > CRASH_FACTOR * E0) return std::numeric_limits<double>::quiet_NaN();
        double relErr = std::fabs(E - E0)/E0;
        if(relErr > maxRelErr) maxRelErr = relErr;
    }
    return maxRelErr * 100.0;
}

double simulateRK4(double dt) {
    int N = int(T/dt);
    double x = x0, v = v0, E = E0;
    double maxRelErr = 0.0;

    for(int i=0; i<N; ++i){
        // k1
        double a1 = -k/m * x;
        double k1x = v, k1v = a1;

        // k2
        double x2 = x + 0.5*dt*k1x;
        double v2 = v + 0.5*dt*k1v;
        double a2 = -k/m * x2;
        double k2x = v2, k2v = a2;

        // k3
        double x3 = x + 0.5*dt*k2x;
        double v3 = v + 0.5*dt*k2v;
        double a3 = -k/m * x3;
        double k3x = v3, k3v = a3;

        // k4
        double x4 = x + dt*k3x;
        double v4 = v + dt*k3v;
        double a4 = -k/m * x4;
        double k4x = v4, k4v = a4;

        // combine
        x += (dt/6.0)*(k1x + 2*k2x + 2*k3x + k4x);
        v += (dt/6.0)*(k1v + 2*k2v + 2*k3v + k4v);

        E = 0.5*m*v*v + 0.5*k*x*x;
        if(E > CRASH_FACTOR * E0) return std::numeric_limits<double>::quiet_NaN();
        double relErr = std::fabs(E - E0)/E0;
        if(relErr > maxRelErr) maxRelErr = relErr;
    }
    return maxRelErr * 100.0;
}

int main(){
    const int STEPS = 80;
    const double dt_min = 0.01, dt_max = 0.80;
    const double ddt = (dt_max - dt_min)/STEPS;

    std::cout << "dt,euler(%),rk2(%),rk4(%)\n";
    std::vector<double> goodEuler, goodRK2, goodRK4;

    for(int i=0; i<=STEPS; ++i){
        double dt = dt_min + i*ddt;
        double eE = simulateEuler(dt);
        double e2 = simulateRK2(dt);
        double e4 = simulateRK4(dt);

        // collect dt if not NaN => “stable”
        if(!std::isnan(eE)) goodEuler.push_back(dt);
        if(!std::isnan(e2)) goodRK2.push_back(dt);
        if(!std::isnan(e4)) goodRK4.push_back(dt);

        std::cout << std::fixed << std::setprecision(3)
                  << dt << "," 
                  << (std::isnan(eE) ? -1.0 : eE) << ","
                  << (std::isnan(e2) ? -1.0 : e2) << ","
                  << (std::isnan(e4) ? -1.0 : e4) << "\n";
    }

    auto last = [](const std::vector<double>& v){
        return v.empty() ? 0.0 : v.back();
    };

    std::cout << "\nLargest stable dt:\n"
              << "  Euler: " << std::setprecision(3) << last(goodEuler) << " s\n"
              << "    RK2: " << std::setprecision(3) << last(goodRK2)   << " s\n"
              << "    RK4: " << std::setprecision(3) << last(goodRK4)   << " s\n";

    return 0;
}
