//
// Created by vijay on 23/2/25.
//

#include "Elasticity.h"

void Elasticity::set_up_qph()
{
    triangulation.clear_user_data();
    quadrature_point_history.resize(triangulation.n_active_cells()*quadrature_formula.size());
    unsigned int index = 0;
    for (auto &cell : triangulation.active_cell_iterators())
    {
        cell -> set_user_pointer(&quadrature_point_history[index]);
        index += quadrature_formula.size();
    }
}