//
// Created by vijay on 23/2/25.
//

#include "Elasticity.h"

void Elasticity::set_up_qph()
{
    for (const auto &cell : triangulation.active_cell_iterators())
    {
        quadrature_point_history_field.initialize(cell, quadrature_formula.size());
    }

    for (const auto &cell : triangulation.active_cell_iterators())
    {
        const std::vector<std::shared_ptr<Q_Data>> qp_data =
            quadrature_point_history_field.get_data(cell);

        for (unsigned int q = 0; q < qp_data.size(); ++q)
        {
            qp_data[q]->value_H        = 0.0;
            qp_data[q]->value_H_new    = 0.0;
            //lqp_data[q]->phi_at_gauss   = 0.0;
        }
    }
}
