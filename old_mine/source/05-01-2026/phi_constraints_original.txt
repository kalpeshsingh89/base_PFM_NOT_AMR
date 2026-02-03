

#include "Elasticity.h"
void Elasticity::constraints_phi()
{

    FEValues<2> fe_values(fe,
                          quadrature_formula,
                          update_values | update_gradients |
                          update_quadrature_points | update_JxW_values);
	 FEValues<2> phi_fe_values(phi_fe,
                          quadrature_formula,
                          update_values | update_gradients | update_JxW_values);


    const unsigned int dofs_per_cell = fe.n_dofs_per_cell();
	const unsigned int phi_dofs_per_cell = phi_fe.n_dofs_per_cell();

    const unsigned int n_q_points    = quadrature_formula.size();

    std::vector<Tensor<1,2>> u_grad(n_q_points); // we are forming a vector (vertical array) whose elements are vector i.e. ux,x ux,y
    std::vector<Tensor<1,2>> v_grad(n_q_points); // Every element of the vector (vertical array) is a vector (2 components)


    FEValuesExtractors::Scalar u(0);
    FEValuesExtractors::Scalar v(1);
	std::vector<types::global_dof_index> local_dof_indices(phi_dofs_per_cell);
    SymmetricTensor<2,2> strains;
   for (const auto &cell : dof_handler.active_cell_iterators())
    {
		//double strain_energy_density_plus = 0;
		double strain_energy_density_plus = 0;
   		double strain_energy_density_minus = 0;
        fe_values.reinit(cell);
        history *local_quadrature_points_history = reinterpret_cast<history *>(cell->user_pointer());

        fe_values[u].get_function_gradients(u_new_solution, u_grad);
        fe_values[v].get_function_gradients(u_new_solution, v_grad);

        for (unsigned int q = 0; q < n_q_points; ++q)
		{

		    double exx = u_grad[q][0];
		    double eyy = v_grad[q][1];
		    double exy = 0.5 * (u_grad[q][1] + v_grad[q][0]);


		    strains[0][0] = exx;
		    strains[0][1] = exy;
		    strains[1][0] = exy;
		    strains[1][1] = eyy;

		    // Trace of strain (tr(ϵ) = ε_xx + ε_yy)
		    double tr_strain = trace(strains);

		    // Macaulay brackets for trace (tensile/compressive parts)
		    double Mac_tr_strain_plus  = tr_strain > 0 ? tr_strain : 0;  // ⟨tr(ϵ)⟩₊
		    double Mac_tr_strain_minus = tr_strain < 0 ? tr_strain : 0;  // ⟨tr(ϵ)⟩₋

		    // Principal strains (2D eigenvalues)
		    std::array<double, 2> Principal_Strains = eigenvalues(strains);

		    // Macaulay brackets for principal strains (tensile parts)
		    double Mac_principal_strain_1 = (Principal_Strains[0] > 0) ? Principal_Strains[0] : 0;
		    double Mac_principal_strain_2 = (Principal_Strains[1] > 0) ? Principal_Strains[1] : 0;

		    // Negative parts of principal strains (compressive parts)
		    double Min_principal_strain_1 = (Principal_Strains[0] < 0) ? Principal_Strains[0] : 0;
		    double Min_principal_strain_2 = (Principal_Strains[1] < 0) ? Principal_Strains[1] : 0;

		    // Sum of squared principal strains (for tr(ϵ²))
		    double tr_sqr_Mac_principal = std::pow(Mac_principal_strain_1, 2)
			                       + std::pow(Mac_principal_strain_2, 2);

		    double tr_sqr_Min_principal = std::pow(Min_principal_strain_1, 2)
			                       + std::pow(Min_principal_strain_2, 2);

		    // Tensile energy density (ψ₀⁺)
		    strain_energy_density_plus += 0.5 * lambda * std::pow(Mac_tr_strain_plus, 2)
			                             + mu * tr_sqr_Mac_principal;

		    // Compressive energy density (ψ₀⁻)
		     strain_energy_density_minus += 0.5 * lambda * std::pow(Mac_tr_strain_minus, 2)
			                              + mu * tr_sqr_Min_principal;


        }
   	if (strain_energy_density_plus < strain_energy_density_minus)
   	{
   		// Loop over local dofs for damage and set φ = 0
   		for (unsigned int i = 0; i < phi_dofs_per_cell; ++i)
   		{
   			int global_index = local_dof_indices[i];
   			phi_new_solution[global_index] = 0.0;
   		}
   	}

    }
}



