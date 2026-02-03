//
// Created by vijay on 23/2/25.
//

#include "Elasticity.h"

void Elasticity::update_qph()
{

    FEValues<2> fe_values(fe,
                          quadrature_formula,
                          update_values | update_gradients |
                          update_quadrature_points | update_JxW_values);

    const unsigned int n_q_points    = quadrature_formula.size();

    std::vector<Tensor<1,2>> ux_grad(n_q_points); // we are forming a vector (vertical array) whose elements are vector i.e. ux,x ux,y
    std::vector<Tensor<1,2>> uy_grad(n_q_points); // Every element of the vector (vertical array) is a vector (2 components)


    FEValuesExtractors::Scalar ux(0);
    FEValuesExtractors::Scalar uy(1);

    for (const auto &cell : dof_handler.active_cell_iterators())
    {

        fe_values.reinit(cell);
        history *local_quadrature_points_history = reinterpret_cast<history *>(cell->user_pointer());

        fe_values[ux].get_function_gradients(u_new_solution, ux_grad);
        fe_values[uy].get_function_gradients(u_new_solution, uy_grad);

        for (unsigned int q = 0; q < n_q_points; ++q)
        {
            // Calculating the components of strain tensor

            double exx = ux_grad[q][0];
            double eyy = uy_grad[q][1];
            double exy = 0.5*(ux_grad[q][1]+uy_grad[q][0]);

            // Calculating the components of stress tensor

            double sxx = lambda*(ux_grad[q][0]+uy_grad[q][1]) + mu*(ux_grad[q][0]+ux_grad[q][0]);
            double sxy = mu*(ux_grad[q][1] + uy_grad[q][0]);
            double syy = lambda*(ux_grad[q][0]+uy_grad[q][1]) + mu*(uy_grad[q][1]+uy_grad[q][1]);

            // Calculating strain energy density

            double strain_energy_density = 0.5*sxx*exx+0.5*syy*eyy+sxy*exy;
            //double strain_energy_density = 0.5*syy*eyy;


            if (strain_energy_density > local_quadrature_points_history[q].history_variable)
            {
                local_quadrature_points_history[q].history_variable = strain_energy_density;
            }
            //simply store the cell index in each Gauss point. We average it in the output and print a per-cell data
            local_quadrature_points_history[q].number = cell->active_cell_index();


        }

    }

}
