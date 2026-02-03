

#include "Elasticity.h"

void Elasticity::make_grid()
{

    GridIn<2> gridin;
    gridin.attach_triangulation(triangulation);
    std::ifstream f("/home/cmml_mtech1/dealii/examples/vijaya_source/1/mesh/geometry_2.msh");
    
    gridin.read_msh(f);
    triangulation.refine_global(1);
    std::cout << "Number of active cells: " << triangulation.n_active_cells() << std::endl;
}

