//
// Created by vijay on 23/2/25.
//

#include "Elasticity.h"  

void Elasticity::update_qph()
{

	FEValues<2> phi_fe_values(phi_fe,
					  quadrature_formula,
					  update_values | update_gradients | update_JxW_values
					  | update_quadrature_points);

    const unsigned int n_q_points    = quadrature_formula.size();

	for (const auto &cell : phi_dof_handler.active_cell_iterators())
	{
		const std::vector<std::shared_ptr<Q_Data>> qp_data =
            quadrature_point_history_field.get_data(cell);

		for (unsigned int q_index = 0; q_index < qp_data.size(); ++q_index)
            qp_data[q_index]->value_H = qp_data[q_index]->value_H_new;
	}
}
