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

    std::vector<Tensor<1,2>> u_grad(n_q_points); // we are forming a vector (vertical array) whose elements are vector i.e. ux,x ux,y
    std::vector<Tensor<1,2>> v_grad(n_q_points); // Every element of the vector (vertical array) is a vector (2 components)


    FEValuesExtractors::Scalar u(0);
    FEValuesExtractors::Scalar v(1);

    SymmetricTensor<2,2> strains;
    double Mac_first_principal_strain;
    double Mac_second_principal_strain;
    double Mac_tr_strain;
    double tr_sqr_Mac_principal_strain;

    for (const auto &cell : dof_handler.active_cell_iterators())
    {

        fe_values.reinit(cell);
        history *local_quadrature_points_history = reinterpret_cast<history *>(cell->user_pointer());

        fe_values[u].get_function_gradients(u_new_solution, u_grad);
        fe_values[v].get_function_gradients(u_new_solution, v_grad);

        for (unsigned int q = 0; q < n_q_points; ++q) {
            // Calculating the components of strain tensor

            double exx = u_grad[q][0];
            double eyy = v_grad[q][1];
            double exy = 0.5 * (u_grad[q][1] + v_grad[q][0]);
            strains[0][0] = exx;
            strains[0][1] = exy;
            strains[1][0] = exy;
            strains[1][1] = eyy;
            double tr_strain = trace(strains);
            Mac_tr_strain = tr_strain > 0 ? tr_strain : 0;
            std::array<double,2> Principal_Strains = eigenvalues(strains);
            Mac_first_principal_strain = (Principal_Strains[0] > 0) ? Principal_Strains[0] : 0;
            Mac_second_principal_strain = (Principal_Strains[1] > 0) ? Principal_Strains[1] : 0;
            tr_sqr_Mac_principal_strain = std::pow(Mac_first_principal_strain,2) + std::pow(Mac_second_principal_strain,2);
            // Calculating strain energy density
            double strain_energy_density = 0.5*lambda*std::pow(Mac_tr_strain,2)+mu*tr_sqr_Mac_principal_strain;
            if (strain_energy_density > local_quadrature_points_history[q].history_variable) {
                local_quadrature_points_history[q].history_variable = strain_energy_density;
            }

        }

    }

}
