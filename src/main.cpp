#include <iostream>
#include <vector>
#include <cmath>
#include <algorithm>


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
// PROGRAMME PRINCIPAL
// ============================================================

int main()
{
    std::cout << "Multiphysics solver starting..." << std::endl;


    // ========================================================
    // 1. DOMAINE PHYSIQUE
    // ========================================================

    double Lx = 2.0;
    double Ly = 1.0;

    int Nx = 8;
    int Ny = 4;

    double dx = Lx / Nx;
    double dy = Ly / Ny;


    // ========================================================
    // 2. PARAMETRES PHYSIQUES / NUMERIQUES
    // ========================================================

    double rho = 1.0;
    double dt = 0.1;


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
    // 8. SOLVEUR DE POISSON PAR JACOBI
    // ========================================================

    int num_iterations = 100;

    // Tolerance RELATIVE : on s'arrete quand le residu maximal
    // est inferieur a (tolerance * residu initial).
    double tolerance = 1e-6;

    // Affichage du residu toutes les print_every iterations
    int print_every = 10;

    // Coefficients du laplacien discret (valables si dx != dy)
    double cx = 1.0 / (dx * dx);
    double cy = 1.0 / (dy * dy);

    // Residu maximal de l'equation de Poisson sur les cellules
    // interieures : laplacien(p) - (rho/dt) * div
    auto compute_max_residual = [&]()
    {
        double max_res = 0.0;

        for (int j = 1; j < Ny - 1; j++)
        {
            for (int i = 1; i < Nx - 1; i++)
            {
                double residual =
                    cx * (
                        pressure[indexP(i + 1, j, Nx)]
                        - 2.0 * pressure[indexP(i, j, Nx)]
                        + pressure[indexP(i - 1, j, Nx)]
                    )
                    +
                    cy * (
                        pressure[indexP(i, j + 1, Nx)]
                        - 2.0 * pressure[indexP(i, j, Nx)]
                        + pressure[indexP(i, j - 1, Nx)]
                    )
                    -
                    (rho / dt) * divergence[indexP(i, j, Nx)];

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
            // Pour l'instant, seulement les cellules intérieures.
            // Les conditions aux limites seront améliorées ensuite.

            for (int j = 1; j < Ny - 1; j++)
            {
                for (int i = 1; i < Nx - 1; i++)
                {
                    pressure_new[indexP(i, j, Nx)] =
                        (
                            cx * (
                                pressure[indexP(i + 1, j, Nx)]
                                + pressure[indexP(i - 1, j, Nx)]
                            )
                            +
                            cy * (
                                pressure[indexP(i, j + 1, Nx)]
                                + pressure[indexP(i, j - 1, Nx)]
                            )
                            - (rho / dt)
                              * divergence[indexP(i, j, Nx)]
                        ) / (2.0 * (cx + cy));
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

    // ========================================================
    // 8b. PROJECTION : CORRECTION DES VITESSES
    // ========================================================

    // u : faces internes (entre deux cellules), i = 1..Nx-1
    for (int j = 0; j < Ny; j++)
    {
        for (int i = 1; i < Nx; i++)
        {
            u[indexU(i, j, Nx)] -=
                (dt / rho) * (pressure[indexP(i, j, Nx)] - pressure[indexP(i - 1, j, Nx)]) / dx;
        }
    }

    // v : faces internes, j = 1..Ny-1
    for (int j = 1; j < Ny; j++)
    {
        for (int i = 0; i < Nx; i++)
        {
            v[indexV(i, j, Nx)] -=
                (dt / rho) * (pressure[indexP(i, j, Nx)] - pressure[indexP(i, j - 1, Nx)]) / dy;
        }
    }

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
    // 8c. VERIFICATION : DIVERGENCE APRES PROJECTION
    // ========================================================

    double max_div_after = 0.0;

    for (int j = 1; j < Ny - 1; j++)
    {
        for (int i = 1; i < Nx - 1; i++)
        {
            double d =
                (u[indexU(i + 1, j, Nx)] - u[indexU(i, j, Nx)]) / dx + (v[indexV(i, j + 1, Nx)] - v[indexV(i, j, Nx)]) / dy;

            divergence[indexP(i, j, Nx)] = d;
            max_div_after = std::max(max_div_after, std::abs(d));
        }
    }

    std::cout << "Max divergence after projection (interior cells) = "
              << max_div_after << " 1/s" << std::endl;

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