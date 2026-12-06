#include <iostream>
#include <stdexcept>
#include <nlohmann/json.hpp>
#include <vector>
#include <cmath>
#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <string>


// ============================================================
// INDEXATION DES CHAMPS DE LA GRILLE MAC
// ============================================================

// Pression : Nx valeurs par ligne
int indexP(int i, int j, int Nx)
{
    return i + Nx * j;
}


// Vitesse horizontale u : Nx + 1 valeurs par ligne
int indexU(int i, int j, int Nx)
{
    return i + (Nx + 1) * j;
}


// Vitesse verticale v : Nx valeurs par ligne
int indexV(int i, int j, int Nx)
{
    return i + Nx * j;
}


// ============================================================
// LECTURE DES PARAMETRES DEPUIS UN FICHIER JSON
// ============================================================

// Tous les parametres de la simulation. Les valeurs ci-dessous sont
// les valeurs par defaut : elles sont utilisees si une cle est
// absente du fichier JSON.
struct Parameters
{
    double Lx = 2.0;
    double Ly = 1.0;
    int Nx = 8;
    int Ny = 4;

    double rho = 1.0;
    double dt = 0.1;

    int max_iterations = 2000;
    double tolerance = 1e-6;
    double omega = 0.8;
    int print_every = 100;

    std::string output_dir = "output";

    // Choix du test : "projection" (cas de la grille 8 x 4) ou
    // "advection" (transport d'un scalaire par un ecoulement impose)
    std::string test_case = "projection";

    // Parametres du test d'advection
    std::string flow = "uniform";       // "uniform" ou "rotation"
    std::string integrator = "rk2";     // "rk2" ou "euler"
    double velocity_x = 1.0;            // ecoulement uniforme
    double velocity_y = 0.2;
    double rotation_rate = 1.0;         // rotation solide (rad/s)
    int n_steps = 100;
    int output_every = 10;

    // Parametres du test de Taylor-Green (boucle en temps complete)
    double viscosity = 0.0;             // viscosite cinematique nu
    bool advect = true;                 // advection de la vitesse
};


Parameters readParameters(const std::string& filename)
{
    std::ifstream file(filename);

    if (!file)
    {
        throw std::runtime_error("Cannot open parameter file: " + filename);
    }

    // Lance une exception si le JSON est mal forme
    nlohmann::json j;
    file >> j;

    Parameters p;

    p.Lx = j.value("Lx", p.Lx);
    p.Ly = j.value("Ly", p.Ly);
    p.Nx = j.value("Nx", p.Nx);
    p.Ny = j.value("Ny", p.Ny);

    p.rho = j.value("rho", p.rho);
    p.dt = j.value("dt", p.dt);

    p.max_iterations = j.value("max_iterations", p.max_iterations);
    p.tolerance = j.value("tolerance", p.tolerance);
    p.omega = j.value("omega", p.omega);
    p.print_every = j.value("print_every", p.print_every);

    p.output_dir = j.value("output_dir", p.output_dir);

    p.test_case = j.value("test_case", p.test_case);
    p.flow = j.value("flow", p.flow);
    p.integrator = j.value("integrator", p.integrator);
    p.velocity_x = j.value("velocity_x", p.velocity_x);
    p.velocity_y = j.value("velocity_y", p.velocity_y);
    p.rotation_rate = j.value("rotation_rate", p.rotation_rate);
    p.n_steps = j.value("n_steps", p.n_steps);
    p.output_every = j.value("output_every", p.output_every);

    p.viscosity = j.value("viscosity", p.viscosity);
    p.advect = j.value("advect", p.advect);

    // Verifications de coherence
    if (p.Lx <= 0.0 || p.Ly <= 0.0)
    {
        throw std::runtime_error("Lx and Ly must be positive");
    }
    if (p.Nx < 3 || p.Ny < 3)
    {
        throw std::runtime_error("Nx and Ny must be at least 3");
    }
    if (p.rho <= 0.0 || p.dt <= 0.0)
    {
        throw std::runtime_error("rho and dt must be positive");
    }
    if (p.omega <= 0.0 || p.omega > 1.0)
    {
        throw std::runtime_error("omega must be in ]0, 1]");
    }
    if (p.max_iterations < 1 || p.print_every < 1 || p.tolerance <= 0.0)
    {
        throw std::runtime_error(
            "max_iterations, print_every and tolerance must be positive");
    }

    if (p.test_case != "projection" && p.test_case != "advection"
        && p.test_case != "taylor_green")
    {
        throw std::runtime_error(
            "test_case must be \"projection\", \"advection\" "
            "or \"taylor_green\"");
    }
    if (p.viscosity < 0.0)
    {
        throw std::runtime_error("viscosity must be non-negative");
    }

    // Stabilite du schema explicite de diffusion
    {
        double ddx = p.Lx / p.Nx;
        double ddy = p.Ly / p.Ny;
        double limit =
            p.viscosity * p.dt * (1.0 / (ddx * ddx) + 1.0 / (ddy * ddy));

        if (limit > 0.5)
        {
            throw std::runtime_error(
                "viscosity * dt * (1/dx^2 + 1/dy^2) must be <= 0.5 "
                "(explicit diffusion is unstable)");
        }
    }
    if (p.flow != "uniform" && p.flow != "rotation")
    {
        throw std::runtime_error("flow must be \"uniform\" or \"rotation\"");
    }
    if (p.integrator != "rk2" && p.integrator != "euler")
    {
        throw std::runtime_error(
            "integrator must be \"rk2\" or \"euler\"");
    }
    if (p.n_steps < 1 || p.output_every < 1)
    {
        throw std::runtime_error("n_steps and output_every must be positive");
    }

    return p;
}


// ============================================================
// SORTIE VTK (FORMAT LEGACY ASCII, LISIBLE PAR PARAVIEW)
// ============================================================

// Ecrit un champ scalaire sur une grille reguliere de nx x ny points.
// Le point (i, j) est situe en (origin_x + i*dx, origin_y + j*dy).
// Les valeurs sont dans l'ordre de nos tableaux : i varie le plus vite.
void writeVTK(
    const std::string& filename,
    const std::string& field_name,
    const std::vector<double>& values,
    int nx, int ny,
    double origin_x, double origin_y,
    double dx, double dy)
{
    std::ofstream file(filename);

    if (!file)
    {
        std::cerr << "Cannot open " << filename << std::endl;
        return;
    }

    file << "# vtk DataFile Version 3.0\n";
    file << field_name << "\n";
    file << "ASCII\n";
    file << "DATASET STRUCTURED_POINTS\n";
    file << "DIMENSIONS " << nx << " " << ny << " 1\n";
    file << "ORIGIN " << origin_x << " " << origin_y << " 0\n";
    file << "SPACING " << dx << " " << dy << " 1\n";
    file << "POINT_DATA " << nx * ny << "\n";
    file << "SCALARS " << field_name << " double 1\n";
    file << "LOOKUP_TABLE default\n";

    file << std::setprecision(10);

    for (int j = 0; j < ny; j++)
    {
        for (int i = 0; i < nx; i++)
        {
            file << values[i + nx * j] << "\n";
        }
    }
}


// ============================================================
// ADVECTION SEMI-LAGRANGIENNE
// ============================================================

// Interpolation bilinaire d'un champ stocke sur une grille de
// nx x ny points. Le point (a, b) est situe en
// (ox + a*dx, oy + b*dy). Hors de la grille, on prend la valeur
// du bord (la position est ramenee dans la grille).
double bilinear(
    const std::vector<double>& f,
    int nx, int ny,
    double ox, double oy,
    double dx, double dy,
    double x, double y)
{
    double s = (x - ox) / dx;
    double t = (y - oy) / dy;

    s = std::clamp(s, 0.0, double(nx - 1));
    t = std::clamp(t, 0.0, double(ny - 1));

    int a = std::min(int(std::floor(s)), nx - 2);
    int b = std::min(int(std::floor(t)), ny - 2);

    double alpha = s - a;
    double beta = t - b;

    return
        (1.0 - alpha) * (1.0 - beta) * f[a + nx * b]
        + alpha * (1.0 - beta) * f[(a + 1) + nx * b]
        + (1.0 - alpha) * beta * f[a + nx * (b + 1)]
        + alpha * beta * f[(a + 1) + nx * (b + 1)];
}


// Vitesse (ux, vy) en un point quelconque (x, y) : chaque composante
// est interpolee depuis sa propre grille MAC.
void velocityAt(
    const std::vector<double>& u,
    const std::vector<double>& v,
    int Nx, int Ny,
    double dx, double dy,
    double x, double y,
    double& ux, double& vy)
{
    ux = bilinear(u, Nx + 1, Ny, 0.0, 0.5 * dy, dx, dy, x, y);
    vy = bilinear(v, Nx, Ny + 1, 0.5 * dx, 0.0, dx, dy, x, y);
}


// Remonte la trajectoire de t_n+1 vers t_n : position (xb, yb) d'ou
// vient la particule qui arrive en (x, y).
void backtrace(
    const std::vector<double>& u,
    const std::vector<double>& v,
    int Nx, int Ny,
    double dx, double dy,
    double dt,
    bool use_rk2,
    double x, double y,
    double& xb, double& yb)
{
    double ux, vy;

    velocityAt(u, v, Nx, Ny, dx, dy, x, y, ux, vy);

    if (!use_rk2)
    {
        // Euler explicite
        xb = x - dt * ux;
        yb = y - dt * vy;
        return;
    }

    // Point milieu (Runge-Kutta d'ordre 2)
    double xm = x - 0.5 * dt * ux;
    double ym = y - 0.5 * dt * vy;

    velocityAt(u, v, Nx, Ny, dx, dy, xm, ym, ux, vy);

    xb = x - dt * ux;
    yb = y - dt * vy;
}


// Advection d'un scalaire q (stocke aux centres des cellules)
void advectScalar(
    const std::vector<double>& q,
    std::vector<double>& q_new,
    const std::vector<double>& u,
    const std::vector<double>& v,
    int Nx, int Ny,
    double dx, double dy,
    double dt,
    bool use_rk2)
{
    for (int j = 0; j < Ny; j++)
    {
        for (int i = 0; i < Nx; i++)
        {
            double x = (i + 0.5) * dx;
            double y = (j + 0.5) * dy;

            double xb, yb;

            backtrace(u, v, Nx, Ny, dx, dy, dt, use_rk2, x, y, xb, yb);

            q_new[i + Nx * j] =
                bilinear(q, Nx, Ny, 0.5 * dx, 0.5 * dy, dx, dy, xb, yb);
        }
    }
}


// Test : une gaussienne est transportee par un ecoulement impose.
// La solution exacte est la meme gaussienne, deplacee.
void runAdvectionTest(const Parameters& params)
{
    int Nx = params.Nx;
    int Ny = params.Ny;
    double dx = params.Lx / Nx;
    double dy = params.Ly / Ny;
    double dt = params.dt;
    bool use_rk2 = (params.integrator == "rk2");
    bool rotation = (params.flow == "rotation");

    std::vector<double> u((Nx + 1) * Ny, 0.0);
    std::vector<double> v(Nx * (Ny + 1), 0.0);
    std::vector<double> q(Nx * Ny, 0.0);
    std::vector<double> q_new(Nx * Ny, 0.0);
    std::vector<double> q_exact(Nx * Ny, 0.0);

    // Centre de rotation et parametres de la gaussienne
    double xc = 0.5 * params.Lx;
    double yc = 0.5 * params.Ly;
    double sigma = 0.06 * params.Ly;
    double radius = 0.25 * params.Ly;

    // Champ de vitesse (constant dans le temps), a la position
    // exacte de chaque face
    for (int j = 0; j < Ny; j++)
    {
        for (int i = 0; i <= Nx; i++)
        {
            double y = (j + 0.5) * dy;

            u[i + (Nx + 1) * j] =
                rotation ? -params.rotation_rate * (y - yc)
                         : params.velocity_x;
        }
    }

    for (int j = 0; j <= Ny; j++)
    {
        for (int i = 0; i < Nx; i++)
        {
            double x = (i + 0.5) * dx;

            v[i + Nx * j] =
                rotation ? params.rotation_rate * (x - xc)
                         : params.velocity_y;
        }
    }

    // Position du centre de la gaussienne a l'instant t
    auto blobCenter = [&](double t, double& bx, double& by)
    {
        if (rotation)
        {
            double theta = params.rotation_rate * t;
            bx = xc + radius * std::cos(theta);
            by = yc + radius * std::sin(theta);
        }
        else
        {
            bx = 0.3 * params.Lx + params.velocity_x * t;
            by = 0.5 * params.Ly + params.velocity_y * t;
        }
    };

    // Remplit un tableau avec la gaussienne centree en (bx, by)
    auto fillBlob = [&](std::vector<double>& field, double bx, double by)
    {
        for (int j = 0; j < Ny; j++)
        {
            for (int i = 0; i < Nx; i++)
            {
                double x = (i + 0.5) * dx;
                double y = (j + 0.5) * dy;

                field[i + Nx * j] =
                    std::exp(
                        -((x - bx) * (x - bx) + (y - by) * (y - by))
                        / (2.0 * sigma * sigma));
            }
        }
    };

    double bx, by;
    blobCenter(0.0, bx, by);
    fillBlob(q, bx, by);

    // Nombre de CFL (n'est pas une limite de stabilite ici)
    double max_speed = 0.0;
    for (double value : u)
    {
        max_speed = std::max(max_speed, std::abs(value));
    }
    for (double value : v)
    {
        max_speed = std::max(max_speed, std::abs(value));
    }

    std::cout << std::endl;
    std::cout << "Advection test: flow = " << params.flow
              << ", integrator = " << params.integrator
              << ", grid " << Nx << " x " << Ny
              << ", dt = " << dt
              << ", CFL = " << max_speed * dt / std::min(dx, dy)
              << std::endl;

    std::filesystem::create_directories(params.output_dir);

    // Ecriture des champs au pas donne
    auto writeStep = [&](int step)
    {
        std::ostringstream tag;
        tag << std::setw(4) << std::setfill('0') << step;
        std::string suffix = "_" + tag.str() + ".vtk";

        writeVTK(params.output_dir + "/q" + suffix, "q", q,
                 Nx, Ny, 0.5 * dx, 0.5 * dy, dx, dy);
        writeVTK(params.output_dir + "/q_exact" + suffix, "q_exact",
                 q_exact, Nx, Ny, 0.5 * dx, 0.5 * dy, dx, dy);
    };

    // Erreurs par rapport a la solution exacte, masse et maximum
    auto report = [&](double t)
    {
        double bxe, bye;
        blobCenter(t, bxe, bye);
        fillBlob(q_exact, bxe, bye);

        double max_error = 0.0;
        double l2_error = 0.0;
        double mass = 0.0;
        double q_max = 0.0;

        for (int k = 0; k < Nx * Ny; k++)
        {
            double e = q[k] - q_exact[k];
            max_error = std::max(max_error, std::abs(e));
            l2_error += e * e * dx * dy;
            mass += q[k] * dx * dy;
            q_max = std::max(q_max, q[k]);
        }

        std::cout << "t = " << t
                  << " : max q = " << q_max
                  << ", mass = " << mass
                  << ", max error = " << max_error
                  << ", L2 error = " << std::sqrt(l2_error)
                  << std::endl;
    };

    report(0.0);
    writeStep(0);

    for (int step = 1; step <= params.n_steps; step++)
    {
        advectScalar(q, q_new, u, v, Nx, Ny, dx, dy, dt, use_rk2);
        q.swap(q_new);

        if (step % params.output_every == 0 || step == params.n_steps)
        {
            report(step * dt);
            writeStep(step);
        }
    }

    std::cout << "Advection test finished." << std::endl;
}


// ============================================================
// BOUCLE EN TEMPS : ADVECTION, DIFFUSION, PROJECTION
// ============================================================

// Advection semi-lagrangienne des deux composantes de la vitesse.
// Chaque composante est transportee depuis sa propre grille.
// Les faces de paroi (vitesse normale) sont mises a zero.
void advectVelocity(
    const std::vector<double>& u,
    const std::vector<double>& v,
    std::vector<double>& u_new,
    std::vector<double>& v_new,
    int Nx, int Ny,
    double dx, double dy,
    double dt,
    bool use_rk2)
{
    for (int j = 0; j < Ny; j++)
    {
        for (int i = 0; i <= Nx; i++)
        {
            int k = i + (Nx + 1) * j;

            if (i == 0 || i == Nx)
            {
                u_new[k] = 0.0;
                continue;
            }

            double x = i * dx;
            double y = (j + 0.5) * dy;
            double xb, yb;

            backtrace(u, v, Nx, Ny, dx, dy, dt, use_rk2, x, y, xb, yb);

            u_new[k] =
                bilinear(u, Nx + 1, Ny, 0.0, 0.5 * dy, dx, dy, xb, yb);
        }
    }

    for (int j = 0; j <= Ny; j++)
    {
        for (int i = 0; i < Nx; i++)
        {
            int k = i + Nx * j;

            if (j == 0 || j == Ny)
            {
                v_new[k] = 0.0;
                continue;
            }

            double x = (i + 0.5) * dx;
            double y = j * dy;
            double xb, yb;

            backtrace(u, v, Nx, Ny, dx, dy, dt, use_rk2, x, y, xb, yb);

            v_new[k] =
                bilinear(v, Nx, Ny + 1, 0.5 * dx, 0.0, dx, dy, xb, yb);
        }
    }
}


// Diffusion visqueuse explicite : u_t = nu * laplacien(u).
// Parois a glissement libre : la derivee normale de la vitesse
// tangentielle est nulle (valeur fantome = valeur de la face).
void diffuseVelocity(
    const std::vector<double>& u,
    const std::vector<double>& v,
    std::vector<double>& u_new,
    std::vector<double>& v_new,
    int Nx, int Ny,
    double dx, double dy,
    double dt,
    double nu)
{
    double cx = 1.0 / (dx * dx);
    double cy = 1.0 / (dy * dy);

    for (int j = 0; j < Ny; j++)
    {
        for (int i = 0; i <= Nx; i++)
        {
            int k = i + (Nx + 1) * j;

            if (i == 0 || i == Nx)
            {
                u_new[k] = u[k];
                continue;
            }

            double uc = u[k];
            double ue = u[k + 1];
            double uw = u[k - 1];
            double un = (j < Ny - 1) ? u[k + (Nx + 1)] : uc;
            double us = (j > 0) ? u[k - (Nx + 1)] : uc;

            u_new[k] =
                uc + nu * dt * (
                    cx * (ue - 2.0 * uc + uw)
                    + cy * (un - 2.0 * uc + us));
        }
    }

    for (int j = 0; j <= Ny; j++)
    {
        for (int i = 0; i < Nx; i++)
        {
            int k = i + Nx * j;

            if (j == 0 || j == Ny)
            {
                v_new[k] = v[k];
                continue;
            }

            double vc = v[k];
            double vn = v[k + Nx];
            double vs = v[k - Nx];
            double ve = (i < Nx - 1) ? v[k + 1] : vc;
            double vw = (i > 0) ? v[k - 1] : vc;

            v_new[k] =
                vc + nu * dt * (
                    cx * (ve - 2.0 * vc + vw)
                    + cy * (vn - 2.0 * vc + vs));
        }
    }
}


// Resultats de la projection (pour les diagnostics)
struct ProjectionStats
{
    int iterations = 0;
    bool converged = false;
    double max_div_after = 0.0;
};


// Projection : resout Poisson (Jacobi amorti, parois de Neumann),
// corrige la vitesse et mesure la divergence restante.
// La pression du pas precedent sert de point de depart.
ProjectionStats projectVelocity(
    std::vector<double>& u,
    std::vector<double>& v,
    std::vector<double>& pressure,
    std::vector<double>& pressure_new,
    std::vector<double>& divergence,
    int Nx, int Ny,
    double dx, double dy,
    double rho, double dt,
    double tolerance, double omega, int max_iterations)
{
    ProjectionStats stats;

    double cx = 1.0 / (dx * dx);
    double cy = 1.0 / (dy * dy);

    // Divergence de la vitesse provisoire
    for (int j = 0; j < Ny; j++)
    {
        for (int i = 0; i < Nx; i++)
        {
            divergence[i + Nx * j] =
                (u[(i + 1) + (Nx + 1) * j] - u[i + (Nx + 1) * j]) / dx
                + (v[i + Nx * (j + 1)] - v[i + Nx * j]) / dy;
        }
    }

    // Taille du second membre : sert de reference pour la tolerance
    double rhs_max = 0.0;
    double div_max = 0.0;

    for (double value : divergence)
    {
        div_max = std::max(div_max, std::abs(value));
    }

    rhs_max = rho / dt * div_max;

    // Echelle de la divergence "negligeable" : 1e-10 fois le gradient
    // de vitesse typique (vitesse maximale / taille de maille)
    double speed_max = 0.0;

    for (double value : u)
    {
        speed_max = std::max(speed_max, std::abs(value));
    }
    for (double value : v)
    {
        speed_max = std::max(speed_max, std::abs(value));
    }

    double div_floor = 1e-10 * speed_max / std::min(dx, dy);

    if (div_max <= div_floor)
    {
        // Deja a divergence nulle (aux erreurs d'arrondi pres) :
        // la pression est nulle
        std::fill(pressure.begin(), pressure.end(), 0.0);
        stats.converged = true;
    }
    else
    {
        auto neighbours = [&](int i, int j, double& sum, double& diag)
        {
            sum = 0.0;
            diag = 0.0;

            if (i > 0)
            {
                sum += cx * pressure[(i - 1) + Nx * j];
                diag += cx;
            }
            if (i < Nx - 1)
            {
                sum += cx * pressure[(i + 1) + Nx * j];
                diag += cx;
            }
            if (j > 0)
            {
                sum += cy * pressure[i + Nx * (j - 1)];
                diag += cy;
            }
            if (j < Ny - 1)
            {
                sum += cy * pressure[i + Nx * (j + 1)];
                diag += cy;
            }
        };

        auto max_residual = [&]()
        {
            double max_res = 0.0;

            for (int j = 0; j < Ny; j++)
            {
                for (int i = 0; i < Nx; i++)
                {
                    double sum, diag;
                    neighbours(i, j, sum, diag);

                    double r =
                        sum - diag * pressure[i + Nx * j]
                        - (rho / dt) * divergence[i + Nx * j];

                    max_res = std::max(max_res, std::abs(r));
                }
            }

            return max_res;
        };

        stats.converged = (max_residual() < tolerance * rhs_max);

        while (!stats.converged && stats.iterations < max_iterations)
        {
            for (int j = 0; j < Ny; j++)
            {
                for (int i = 0; i < Nx; i++)
                {
                    double sum, diag;
                    neighbours(i, j, sum, diag);

                    double p_jacobi =
                        (sum - (rho / dt) * divergence[i + Nx * j]) / diag;

                    pressure_new[i + Nx * j] =
                        (1.0 - omega) * pressure[i + Nx * j]
                        + omega * p_jacobi;
                }
            }

            pressure.swap(pressure_new);
            stats.iterations++;

            stats.converged = (max_residual() < tolerance * rhs_max);
        }

        // Pression moyenne nulle
        double mean = 0.0;

        for (double value : pressure)
        {
            mean += value;
        }

        mean /= pressure.size();

        for (double& value : pressure)
        {
            value -= mean;
        }
    }

    // Correction de la vitesse (faces internes seulement)
    for (int j = 0; j < Ny; j++)
    {
        for (int i = 1; i < Nx; i++)
        {
            u[i + (Nx + 1) * j] -=
                (dt / rho)
                * (pressure[i + Nx * j] - pressure[(i - 1) + Nx * j]) / dx;
        }
    }

    for (int j = 1; j < Ny; j++)
    {
        for (int i = 0; i < Nx; i++)
        {
            v[i + Nx * j] -=
                (dt / rho)
                * (pressure[i + Nx * j] - pressure[i + Nx * (j - 1)]) / dy;
        }
    }

    // Divergence apres projection (toutes les cellules)
    for (int j = 0; j < Ny; j++)
    {
        for (int i = 0; i < Nx; i++)
        {
            double d =
                (u[(i + 1) + (Nx + 1) * j] - u[i + (Nx + 1) * j]) / dx
                + (v[i + Nx * (j + 1)] - v[i + Nx * j]) / dy;

            divergence[i + Nx * j] = d;
            stats.max_div_after = std::max(stats.max_div_after, std::abs(d));
        }
    }

    return stats;
}


// Test de Taylor-Green dans une boite a parois a glissement libre.
// Fonction de courant psi = sin(pi x/Lx) sin(pi y/Ly) :
//   u =  (pi/Ly) sin(pi x/Lx) cos(pi y/Ly)
//   v = -(pi/Lx) cos(pi x/Lx) sin(pi y/Ly)
// Solution exacte des equations de Navier-Stokes :
//   le champ garde sa forme et decroit comme exp(-nu k^2 t),
//   avec k^2 = pi^2 (1/Lx^2 + 1/Ly^2).
void runTaylorGreenTest(const Parameters& params)
{
    const double pi = 3.14159265358979323846;

    int Nx = params.Nx;
    int Ny = params.Ny;
    double Lx = params.Lx;
    double Ly = params.Ly;
    double dx = Lx / Nx;
    double dy = Ly / Ny;
    double dt = params.dt;
    double nu = params.viscosity;
    bool use_rk2 = (params.integrator == "rk2");

    double k2 = pi * pi * (1.0 / (Lx * Lx) + 1.0 / (Ly * Ly));

    std::vector<double> u((Nx + 1) * Ny, 0.0);
    std::vector<double> v(Nx * (Ny + 1), 0.0);
    std::vector<double> u_new(u.size(), 0.0);
    std::vector<double> v_new(v.size(), 0.0);
    std::vector<double> u0(u.size(), 0.0);
    std::vector<double> v0(v.size(), 0.0);
    std::vector<double> pressure(Nx * Ny, 0.0);
    std::vector<double> pressure_new(Nx * Ny, 0.0);
    std::vector<double> divergence(Nx * Ny, 0.0);

    // Etat initial, a la position exacte de chaque face
    for (int j = 0; j < Ny; j++)
    {
        for (int i = 0; i <= Nx; i++)
        {
            double x = i * dx;
            double y = (j + 0.5) * dy;

            u0[i + (Nx + 1) * j] =
                (pi / Ly) * std::sin(pi * x / Lx) * std::cos(pi * y / Ly);
        }
    }

    for (int j = 0; j <= Ny; j++)
    {
        for (int i = 0; i < Nx; i++)
        {
            double x = (i + 0.5) * dx;
            double y = j * dy;

            v0[i + Nx * j] =
                -(pi / Lx) * std::cos(pi * x / Lx) * std::sin(pi * y / Ly);
        }
    }

    // Les faces de paroi doivent etre exactement nulles
    for (int j = 0; j < Ny; j++)
    {
        u0[0 + (Nx + 1) * j] = 0.0;
        u0[Nx + (Nx + 1) * j] = 0.0;
    }
    for (int i = 0; i < Nx; i++)
    {
        v0[i + Nx * 0] = 0.0;
        v0[i + Nx * Ny] = 0.0;
    }

    u = u0;
    v = v0;

    // Energie cinetique approchee (somme sur les faces)
    auto energy = [&]()
    {
        double e = 0.0;

        for (double value : u)
        {
            e += value * value;
        }
        for (double value : v)
        {
            e += value * value;
        }

        return 0.5 * e * dx * dy;
    };

    double energy0 = energy();

    std::cout << std::endl;
    std::cout << "Taylor-Green test: grid " << Nx << " x " << Ny
              << ", dt = " << dt
              << ", nu = " << nu
              << ", advection = " << (params.advect ? "on" : "off")
              << ", integrator = " << params.integrator
              << std::endl;

    std::filesystem::create_directories(params.output_dir);

    auto writeStep = [&](int step)
    {
        std::ostringstream tag;
        tag << std::setw(4) << std::setfill('0') << step;
        std::string suffix = "_" + tag.str() + ".vtk";

        writeVTK(params.output_dir + "/p" + suffix, "pressure", pressure,
                 Nx, Ny, 0.5 * dx, 0.5 * dy, dx, dy);
        writeVTK(params.output_dir + "/u" + suffix, "u", u,
                 Nx + 1, Ny, 0.0, 0.5 * dy, dx, dy);
        writeVTK(params.output_dir + "/v" + suffix, "v", v,
                 Nx, Ny + 1, 0.5 * dx, 0.0, dx, dy);
    };

    // Diagnostics : energie, erreur sur la vitesse, divergence
    auto report = [&](double t, const ProjectionStats& stats)
    {
        double decay = std::exp(-nu * k2 * t);

        double err2 = 0.0;
        double ref2 = 0.0;

        for (size_t k = 0; k < u.size(); k++)
        {
            double e = u[k] - decay * u0[k];
            err2 += e * e;
            ref2 += (decay * u0[k]) * (decay * u0[k]);
        }
        for (size_t k = 0; k < v.size(); k++)
        {
            double e = v[k] - decay * v0[k];
            err2 += e * e;
            ref2 += (decay * v0[k]) * (decay * v0[k]);
        }

        std::cout << "t = " << t
                  << " : E/E0 = " << energy() / energy0
                  << " (exact " << decay * decay << ")"
                  << ", relative velocity error = "
                  << std::sqrt(err2 / ref2)
                  << ", max div = " << stats.max_div_after
                  << ", Jacobi iterations = " << stats.iterations
                  << (stats.converged ? "" : " (NOT CONVERGED)")
                  << std::endl;
    };

    ProjectionStats stats;
    stats.converged = true;

    report(0.0, stats);
    writeStep(0);

    for (int step = 1; step <= params.n_steps; step++)
    {
        if (params.advect)
        {
            advectVelocity(u, v, u_new, v_new, Nx, Ny, dx, dy, dt, use_rk2);
            u.swap(u_new);
            v.swap(v_new);
        }

        if (nu > 0.0)
        {
            diffuseVelocity(u, v, u_new, v_new, Nx, Ny, dx, dy, dt, nu);
            u.swap(u_new);
            v.swap(v_new);
        }

        stats = projectVelocity(
            u, v, pressure, pressure_new, divergence,
            Nx, Ny, dx, dy, params.rho, dt,
            params.tolerance, params.omega, params.max_iterations);

        if (step % params.output_every == 0 || step == params.n_steps)
        {
            report(step * dt, stats);
            writeStep(step);
        }
    }

    std::cout << "Taylor-Green test finished." << std::endl;
}


// ============================================================
// PROGRAMME PRINCIPAL
// ============================================================

int main(int argc, char** argv)
{
    std::cout << "Multiphysics solver starting..." << std::endl;


    // ========================================================
    // 0. LECTURE DES PARAMETRES (FICHIER JSON)
    // ========================================================

    // Le fichier peut etre donne en argument : ./build/solver autre.json
    std::string parameter_file = "input/case.json";

    if (argc > 1)
    {
        parameter_file = argv[1];
    }

    Parameters params;

    try
    {
        params = readParameters(parameter_file);
    }
    catch (const std::exception& error)
    {
        std::cerr << "Error while reading parameters: "
                  << error.what() << std::endl;
        return 1;
    }

    std::cout << "Parameters read from " << parameter_file << std::endl;

    // Test d'advection : tout est fait dans runAdvectionTest
    if (params.test_case == "advection")
    {
        runAdvectionTest(params);
        return 0;
    }

    // Test de Taylor-Green : boucle en temps complete
    if (params.test_case == "taylor_green")
    {
        runTaylorGreenTest(params);
        return 0;
    }


    // ========================================================
    // 1. DOMAINE PHYSIQUE
    // ========================================================

    double Lx = params.Lx;
    double Ly = params.Ly;

    int Nx = params.Nx;
    int Ny = params.Ny;

    double dx = Lx / Nx;
    double dy = Ly / Ny;


    // ========================================================
    // 2. PARAMETRES PHYSIQUES / NUMERIQUES
    // ========================================================

    double rho = params.rho;
    double dt = params.dt;


    // ========================================================
    // 3. CHAMPS DE LA GRILLE MAC
    // ========================================================

    // Pression au centre des cellules
    std::vector<double> pressure(
        Nx * Ny,
        0.0
    );

    // Nouvelle pression pour Jacobi
    std::vector<double> pressure_new(
        Nx * Ny,
        0.0
    );

    // u sur les faces verticales
    std::vector<double> u(
        (Nx + 1) * Ny,
        0.0
    );

    // v sur les faces horizontales
    std::vector<double> v(
        Nx * (Ny + 1),
        0.0
    );

    // Divergence au centre des cellules
    std::vector<double> divergence(
        Nx * Ny,
        0.0
    );


    // ========================================================
    // 4. CELLULE DE TEST
    // ========================================================

    int test_i = 3;
    int test_j = 2;

    int k = indexP(test_i, test_j, Nx);
    int iu = indexU(test_i, test_j, Nx);
    int iv = indexV(test_i, test_j, Nx);


    // ========================================================
    // 5. CHAMP DE VITESSE ARTIFICIEL POUR NOTRE TEST
    // ========================================================

    // Face gauche
    u[indexU(test_i, test_j, Nx)] = 1.0;

    // Face droite
    u[indexU(test_i + 1, test_j, Nx)] = 3.0;

    // Face du bas
    v[indexV(test_i, test_j, Nx)] = 1.0;

    // Face du haut
    v[indexV(test_i, test_j + 1, Nx)] = 2.0;


    // ========================================================
    // 5b. CONDITIONS AUX LIMITES : PAROIS SOLIDES
    // ========================================================

    // Vitesse normale nulle sur les quatre parois de la boite
    for (int j = 0; j < Ny; j++)
    {
        u[indexU(0, j, Nx)] = 0.0;     // paroi de gauche
        u[indexU(Nx, j, Nx)] = 0.0;    // paroi de droite
    }

    for (int i = 0; i < Nx; i++)
    {
        v[indexV(i, 0, Nx)] = 0.0;     // paroi du bas
        v[indexV(i, Ny, Nx)] = 0.0;    // paroi du haut
    }


    // ========================================================
    // 6. CALCUL DU CHAMP DE DIVERGENCE
    // ========================================================

    for (int j = 0; j < Ny; j++)
    {
        for (int i = 0; i < Nx; i++)
        {
            divergence[indexP(i, j, Nx)] =
                (
                    u[indexU(i + 1, j, Nx)]
                    - u[indexU(i, j, Nx)]
                ) / dx
                +
                (
                    v[indexV(i, j + 1, Nx)]
                    - v[indexV(i, j, Nx)]
                ) / dy;
        }
    }


    // ========================================================
    // 7. AFFICHAGE DES DIVERGENCES NON NULLES
    // ========================================================

    for (int j = 0; j < Ny; j++)
    {
        for (int i = 0; i < Nx; i++)
        {
            double div =
                divergence[indexP(i, j, Nx)];

            if (std::abs(div) > 1e-12)
            {
                std::cout
                    << "Non-zero divergence at cell ("
                    << i << ", " << j << ") = "
                    << div << " 1/s"
                    << std::endl;
            }
        }
    }


    // ========================================================
    // 7b. SORTIE VTK : ETAT INITIAL (PAS 0)
    // ========================================================

    std::filesystem::create_directories(params.output_dir);

    // Ecrit p, u, v et la divergence pour un numero de pas donne.
    // Chaque champ est place a sa vraie position sur la grille MAC :
    //   p et div : centres des cellules
    //   u        : centres des faces verticales
    //   v        : centres des faces horizontales
    auto writeFields = [&](int step)
    {
        std::ostringstream tag;
        tag << std::setw(4) << std::setfill('0') << step;

        std::string suffix = "_" + tag.str() + ".vtk";

        writeVTK(params.output_dir + "/p" + suffix, "pressure", pressure,
                 Nx, Ny, 0.5 * dx, 0.5 * dy, dx, dy);

        writeVTK(params.output_dir + "/div" + suffix, "divergence", divergence,
                 Nx, Ny, 0.5 * dx, 0.5 * dy, dx, dy);

        writeVTK(params.output_dir + "/u" + suffix, "u", u,
                 Nx + 1, Ny, 0.0, 0.5 * dy, dx, dy);

        writeVTK(params.output_dir + "/v" + suffix, "v", v,
                 Nx, Ny + 1, 0.5 * dx, 0.0, dx, dy);
    };

    writeFields(0);


    // ========================================================
    // 8. SOLVEUR DE POISSON PAR JACOBI (PAROIS : NEUMANN)
    // ========================================================

    int num_iterations = params.max_iterations;

    // Tolerance RELATIVE : on s'arrete quand le residu maximal
    // est inferieur a (tolerance * residu initial).
    double tolerance = params.tolerance;

    // Affichage du residu toutes les print_every iterations
    int print_every = params.print_every;

    // Facteur d'amortissement de Jacobi (0 < omega < 1).
    // Avec des parois partout, Jacobi pur (omega = 1) ne converge pas.
    double omega = params.omega;

    // Coefficients du laplacien discret (valables si dx != dy)
    double cx = 1.0 / (dx * dx);
    double cy = 1.0 / (dy * dy);

    // Stencil adapte aux bords : une cellule de bord n'a pas de
    // voisin du cote de la paroi. Le terme correspondant disparait
    // (la face de paroi n'est pas corrigee par la pression).
    // sum  = somme ponderee des pressions des voisins existants
    // diag = somme des coefficients des voisins existants
    auto neighbours = [&](const std::vector<double>& p,
                          int i, int j,
                          double& sum, double& diag)
    {
        sum = 0.0;
        diag = 0.0;

        if (i > 0)
        {
            sum += cx * p[indexP(i - 1, j, Nx)];
            diag += cx;
        }
        if (i < Nx - 1)
        {
            sum += cx * p[indexP(i + 1, j, Nx)];
            diag += cx;
        }
        if (j > 0)
        {
            sum += cy * p[indexP(i, j - 1, Nx)];
            diag += cy;
        }
        if (j < Ny - 1)
        {
            sum += cy * p[indexP(i, j + 1, Nx)];
            diag += cy;
        }
    };

    // Residu maximal de l'equation de Poisson sur TOUTES les cellules
    auto compute_max_residual = [&]()
    {
        double max_res = 0.0;

        for (int j = 0; j < Ny; j++)
        {
            for (int i = 0; i < Nx; i++)
            {
                double sum, diag;
                neighbours(pressure, i, j, sum, diag);

                double residual =
                    sum - diag * pressure[indexP(i, j, Nx)]
                    - (rho / dt) * divergence[indexP(i, j, Nx)];

                max_res = std::max(max_res, std::abs(residual));
            }
        }

        return max_res;
    };

    // Residu initial (avec p = 0 partout)
    double initial_residual = compute_max_residual();
    double max_residual = initial_residual;
    bool converged = false;
    int iterations_done = 0;

    std::cout << std::endl;
    std::cout << "Initial max residual = "
              << initial_residual
              << std::endl;

    if (initial_residual == 0.0)
    {
        // Rien a resoudre : p = 0 est deja solution
        converged = true;
    }
    else
    {
        for (int iter = 0; iter < num_iterations; iter++)
        {
            for (int j = 0; j < Ny; j++)
            {
                for (int i = 0; i < Nx; i++)
                {
                    double sum, diag;
                    neighbours(pressure, i, j, sum, diag);

                    double p_jacobi =
                        (
                            sum
                            - (rho / dt)
                              * divergence[indexP(i, j, Nx)]
                        ) / diag;

                    // Jacobi amorti : melange avec l'ancienne valeur
                    pressure_new[indexP(i, j, Nx)] =
                        (1.0 - omega) * pressure[indexP(i, j, Nx)]
                        + omega * p_jacobi;
                }
            }


            // p^(k+1) devient le nouveau p^(k)
            pressure.swap(pressure_new);

            max_residual = compute_max_residual();
            iterations_done = iter + 1;

            if (iterations_done % print_every == 0)
            {
                std::cout << "Iteration " << iterations_done
                          << " : max residual = "
                          << max_residual
                          << std::endl;
            }

            if (max_residual < tolerance * initial_residual)
            {
                converged = true;
                break;
            }
        }
    }

    if (converged)
    {
        std::cout << "Converged after "
                  << iterations_done
                  << " iterations (final residual = "
                  << max_residual << ")"
                  << std::endl;
    }
    else
    {
        std::cout << "WARNING: no convergence after "
                  << num_iterations
                  << " iterations (final residual = "
                  << max_residual << ", relative = "
                  << max_residual / initial_residual << ")"
                  << std::endl;
    }

    // Avec des parois partout, la pression n'est definie qu'a une
    // constante pres : on impose une pression moyenne nulle.
    double mean_pressure = 0.0;

    for (double value : pressure)
    {
        mean_pressure += value;
    }

    mean_pressure /= pressure.size();

    for (double& value : pressure)
    {
        value -= mean_pressure;
    }


    // ========================================================
    // 8b. PROJECTION : CORRECTION DES VITESSES
    // ========================================================

    // u : faces internes (entre deux cellules), i = 1..Nx-1
    for (int j = 0; j < Ny; j++)
    {
        for (int i = 1; i < Nx; i++)
        {
            u[indexU(i, j, Nx)] -=
                (dt / rho)
                * (pressure[indexP(i, j, Nx)]
                   - pressure[indexP(i - 1, j, Nx)])
                / dx;
        }
    }

    // v : faces internes, j = 1..Ny-1
    for (int j = 1; j < Ny; j++)
    {
        for (int i = 0; i < Nx; i++)
        {
            v[indexV(i, j, Nx)] -=
                (dt / rho)
                * (pressure[indexP(i, j, Nx)]
                   - pressure[indexP(i, j - 1, Nx)])
                / dy;
        }
    }


    // ========================================================
    // 8c. VERIFICATION : DIVERGENCE APRES PROJECTION
    // ========================================================

    // Maintenant la verification porte sur TOUTES les cellules
    double max_div_after = 0.0;

    for (int j = 0; j < Ny; j++)
    {
        for (int i = 0; i < Nx; i++)
        {
            double d =
                (u[indexU(i + 1, j, Nx)] - u[indexU(i, j, Nx)]) / dx
                + (v[indexV(i, j + 1, Nx)] - v[indexV(i, j, Nx)]) / dy;

            divergence[indexP(i, j, Nx)] = d;
            max_div_after = std::max(max_div_after, std::abs(d));
        }
    }

    std::cout << "Max divergence after projection (all cells) = "
              << max_div_after << " 1/s" << std::endl;


    // ========================================================
    // 8d. SORTIE VTK : ETAT APRES PROJECTION (PAS 1)
    // ========================================================

    writeFields(1);


    // ========================================================
    // 9. INFORMATIONS SUR LA GRILLE
    // ========================================================

    std::cout << std::endl;

    std::cout
        << "Domain size: "
        << Lx << " x " << Ly
        << " m"
        << std::endl;

    std::cout
        << "Grid: "
        << Nx << " x " << Ny
        << std::endl;

    std::cout
        << "dx = " << dx << " m"
        << std::endl;

    std::cout
        << "dy = " << dy << " m"
        << std::endl;

    std::cout
        << "Number of p values: "
        << pressure.size()
        << std::endl;

    std::cout
        << "Number of u values: "
        << u.size()
        << std::endl;

    std::cout
        << "Number of v values: "
        << v.size()
        << std::endl;


    // ========================================================
    // 10. VERIFICATIONS DE NOTRE CELLULE TEST
    // ========================================================

    std::cout << std::endl;

    std::cout
        << "Cell ("
        << test_i << ", "
        << test_j
        << ") corresponds to vector index "
        << k
        << std::endl;

    std::cout
        << "indexP(3,2) = "
        << k
        << std::endl;

    std::cout
        << "indexU(3,2) = "
        << iu
        << std::endl;

    std::cout
        << "indexV(3,2) = "
        << iv
        << std::endl;


    std::cout
        << "u_left = "
        << u[indexU(test_i, test_j, Nx)]
        << std::endl;

    std::cout
        << "u_right = "
        << u[indexU(test_i + 1, test_j, Nx)]
        << std::endl;

    std::cout
        << "v_bottom = "
        << v[indexV(test_i, test_j, Nx)]
        << std::endl;

    std::cout
        << "v_top = "
        << v[indexV(test_i, test_j + 1, Nx)]
        << std::endl;


    std::cout
        << "divergence at test cell = "
        << divergence[indexP(test_i, test_j, Nx)]
        << " 1/s"
        << std::endl;


    std::cout
        << "pressure after Jacobi = "
        << pressure[indexP(test_i, test_j, Nx)]
        << " Pa"
        << std::endl;


    // ========================================================
    // 11. POSITION PHYSIQUE DES CELLULES
    // ========================================================

    std::cout << std::endl;

    for (int j = 0; j < Ny; j++)
    {
        for (int i = 0; i < Nx; i++)
        {
            int cell_index =
                indexP(i, j, Nx);

            double x =
                (i + 0.5) * dx;

            double y =
                (j + 0.5) * dy;

            std::cout
                << "Cell (" << i << ", " << j << ")"
                << " -> index " << cell_index
                << ", center = ("
                << x << ", " << y << ")"
                << std::endl;
        }
    }


    std::cout << std::endl;
    std::cout << "Solver finished." << std::endl;

    return 0;
}
