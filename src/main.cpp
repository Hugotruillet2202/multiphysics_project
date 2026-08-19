#include <iostream>
#include <vector>

int indexP(int i, int j, int Nx)
{
    return i + Nx * j;
}

int indexU(int i, int j, int Nx)
{
    return i + (Nx + 1) * j;
}

int indexV(int i, int j, int Nx)
{
    return i + Nx * j;
}


int main()
{

    double Lx = 2.0;
    double Ly = 1.0;

    int Nx = 8;
    int Ny = 4;

    double dx = Lx/Nx;
    double dy = Ly/Ny;

    std::vector<double>  pressure(Nx * Ny, 0.0);
    std::vector<double> u((Nx + 1) * Ny, 0.0);
    std::vector<double> v(Nx * (Ny + 1), 0.0);
    int i = 3;
    int j = 2;

    int k = indexP(i, j, Nx);
    int iu = indexU(i, j, Nx);
    int iv = indexV(i ,j , Nx);

    std::cout << "Multiphysics solver starting..." << std::endl;

    std::cout << "Domain size: "
              << Lx << "x" << Ly
              << " m" <<std::endl;

    std::cout << "Grid: "
              << Nx << " x " << Ny
              << std::endl;

    std::cout << "dx = " << dx << " m " << std::endl;
    std::cout << "dy = " << dy << " m " << std::endl;

    std::cout << "Number of p values: "
              << pressure.size()
              << std::endl;

    std::cout << "Number of u values: "
              << u.size()
              << std::endl;

    std::cout << "Number of v values: "
              << v.size()
              << std::endl;

    std::cout << "Cell (" << i << ", " << j << ") "
              << "corresponds to a vector index "
              << k
              <<std::endl;

    for (int j = 0; j < Ny; j++)
    {
        for (int i = 0; i < Nx; i++)
        {
            int k = i + Nx * j;

            double x = (i + 0.5) * dx;
            double y = (j + 0.5) * dy;

            std::cout << "Cell (" << i << ", " << j
                      << ") -> index " << k
                      << ", center =  (" << x << ", " << y << ")"
                      << std::endl;
        }
    }

    std::cout << "indexP(3,2) = "
              << k
              << std::endl;

    std::cout << "indexU(3,2) = "
              << iu
              << std::endl;

    std::cout << "indexV(3,2) = "
              << iv
              << std::endl;

    return 0;
}
