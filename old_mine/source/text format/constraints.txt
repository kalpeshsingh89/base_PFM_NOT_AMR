#include "Elasticity.h"

void Elasticity::constraints_phi()
{
    std::cout << "Applying hybrid constraint (Psi+ < Psi-) ..." << std::endl;

    FEValues<2> fe_values(fe,
                          quadrature_formula,
                          update_gradients | update_values | update_quadrature_points | update_JxW_values);

    FEValues<2> phi_fe_values(phi_fe,
                              quadrature_formula,
                              update_values | update_quadrature_points);

    const unsigned int n_q_points = quadrature_formula.size();

    std::vector<double> gp_phi_new_solution(n_q_points);
    std::vector<Tensor<1,2>> u_grad(n_q_points);
    std::vector<Tensor<1,2>> v_grad(n_q_points);

    FEValuesExtractors::Scalar ux(0);
    FEValuesExtractors::Scalar uy(1);

    // ---- Loop over cells ----
    for (const auto &cell : dof_handler.active_cell_iterators()) {
        const DoFHandler<2>::active_cell_iterator phi_cell =
            Triangulation<2>::active_cell_iterator(cell)
                ->as_dof_handler_iterator(phi_dof_handler);

        fe_values.reinit(cell);
        phi_fe_values.reinit(phi_cell);

        phi_fe_values.get_function_values(phi_new_solution, gp_phi_new_solution);
        fe_values[ux].get_function_gradients(u_new_solution, u_grad);
        fe_values[uy].get_function_gradients(u_new_solution, v_grad);

        std::vector<std::shared_ptr<Q_Data>> qp_data =
            quadrature_point_history_field.get_data(phi_cell);

        for (unsigned int q = 0; q < n_q_points; ++q)
        {
            qp_data[q]->phi_at_gauss = gp_phi_new_solution[q];

            SymmetricTensor<2,2> strains;
            strains[0][0] = u_grad[q][0];
            strains[1][1] = v_grad[q][1];
            strains[0][1] = strains[1][0] = 0.5*(u_grad[q][1] + v_grad[q][0]);


            double tr_strain = trace(strains);

            double Mac_tr_strain_plus  = (tr_strain > 0.0) ? tr_strain : 0.0;
            double Mac_tr_strain_minus = (tr_strain < 0.0) ? tr_strain : 0.0;

            std::array<double,2> Principal_Strains = eigenvalues(strains);

            double Mac_principal_strain_1 = (Principal_Strains[0] > 0.0) ? Principal_Strains[0] : 0.0;
            double Mac_principal_strain_2 = (Principal_Strains[1] > 0.0) ? Principal_Strains[1] : 0.0;

            double Min_principal_strain_1 = (Principal_Strains[0] < 0.0) ? Principal_Strains[0] : 0.0;
            double Min_principal_strain_2 = (Principal_Strains[1] < 0.0) ? Principal_Strains[1] : 0.0;

            double tr_sqr_Mac_principal = std::pow(Mac_principal_strain_1, 2.0)
                                        + std::pow(Mac_principal_strain_2, 2.0);

            double tr_sqr_Min_principal = std::pow(Min_principal_strain_1, 2.0)
                                        + std::pow(Min_principal_strain_2, 2.0);

            double psi_plus  = 0.5 * lambda * std::pow(Mac_tr_strain_plus, 2.0)
                                         + mu * tr_sqr_Mac_principal;

            double psi_minus = 0.5 * lambda * std::pow(Mac_tr_strain_minus, 2.0)
                                         + mu * tr_sqr_Min_principal;

            if (psi_plus < psi_minus)
            {

                qp_data[q]->phi_at_gauss = 0;
            }
        }
    }

    // ---- Project modified φ(q) back to nodal φ field ----
    AffineConstraints<double> phi_constraints;
    phi_constraints.close();
    MappingQ1<2> mapping;

    //Vector<double> projected_phi(phi_dof_handler.n_dofs());
    VectorTools::project(MappingQ1<2>(),
                         phi_dof_handler,
                         phi_constraints,
                         quadrature_formula,
                         [&](const typename DoFHandler<2>::active_cell_iterator &cell,
                             const unsigned int q) -> double
                         {
                             const auto qp_data = quadrature_point_history_field.get_data(cell);
                             return qp_data[q]->phi_at_gauss;
                         },
                         projected_phi);

    phi_new_solution = projected_phi;



    std::cout << "Constraint application complete.\n";
}
