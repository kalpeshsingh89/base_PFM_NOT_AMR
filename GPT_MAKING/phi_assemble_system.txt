

#include "Elasticity.h"


void Elasticity::phi_assemble_system()
{
    std::cout << "Assembling for phi is started" << std::endl;
    phi_system_matrix = 0;
    phi_system_rhs = 0;

    //QGauss<2> quadrature_formula(fe.degree + 1);


    FEValues<2> phi_fe_values(phi_fe,
                          quadrature_formula,
                          update_values | update_gradients | update_JxW_values | update_quadrature_points);

    FEValues<2> fe_values(fe,
                          quadrature_formula,
                          update_values | update_gradients | update_JxW_values | update_quadrature_points);


    const unsigned int n_q_points = quadrature_formula.size();
    const unsigned int dofs_per_cell = phi_fe.n_dofs_per_cell();

    FullMatrix<double> cell_matrix(dofs_per_cell, dofs_per_cell);
    Vector<double>     cell_rhs(dofs_per_cell);

    std::vector<types::global_dof_index> local_dof_indices(dofs_per_cell);

    // Storing strain tensor for all Gauss points of a cell in vector strain_values.
    std::vector<SymmetricTensor<2, 2>> strain_values (n_q_points);

    for (const auto &cell : phi_dof_handler.active_cell_iterators())
    {

        // Find corresponding elastic cell (same triangulation, different DoFHandler)
        const DoFHandler<2>::active_cell_iterator u_cell =
            Triangulation<2>::active_cell_iterator(cell)
                ->as_dof_handler_iterator(dof_handler);

        phi_fe_values.reinit(cell);
        fe_values.reinit(u_cell);


        const FEValuesExtractors::Vector displacements(0);
        // Get strain values at quadrature points from u_new_solution and store in strain_values and pass these
        // as input to
        // the H_plus function
        fe_values[displacements].get_function_symmetric_gradients(
            u_new_solution, strain_values);

        // Get quadrature point history
        std::vector<std::shared_ptr<Q_Data>> qpdH =
         quadrature_point_history_field.get_data(cell);


        cell_matrix = 0;
        cell_rhs    = 0;

        for (const unsigned int q_index : phi_fe_values.quadrature_point_indices())
        {

            // Compute positive strain energy
            double H_call = H_plus(strain_values[q_index]);

            // Update history (irreversibility)
            const double H = std::max(H_call, qpdH[q_index]->value_H);
            qpdH[q_index]->value_H_new = H;

            for (const unsigned int i : phi_fe_values.dof_indices())
            {
                auto N_v_i = phi_fe_values.shape_value(i, q_index);
                auto grad_N_v_i = phi_fe_values.shape_grad(i, q_index);

                cell_rhs(i) += (2*lo/Gc*H*N_v_i)*phi_fe_values.JxW(q_index);

               for (const unsigned int j : phi_fe_values.dof_indices())
                {
                   auto N_phi_j = phi_fe_values.shape_value(j, q_index);
                   auto grad_N_phi_j = phi_fe_values.shape_grad(j, q_index);
                    

                   cell_matrix(i, j) += ( (lo*lo*grad_N_v_i*grad_N_phi_j) + (1 + (2*H*lo)/Gc) * (N_v_i*N_phi_j) ) * phi_fe_values.JxW(q_index);
                }
            }
        }
        cell->get_dof_indices(local_dof_indices);

        for (const unsigned int i : phi_fe_values.dof_indices())
            for (const unsigned int j : phi_fe_values.dof_indices())
                phi_system_matrix.add(local_dof_indices[i],
                                  local_dof_indices[j],
                                  cell_matrix(i, j));

        for (const unsigned int i : phi_fe_values.dof_indices())
            phi_system_rhs(local_dof_indices[i]) += cell_rhs(i); 
    }



   std::map<types::global_dof_index, double> boundary_values;

// Keeping the value of phi as 1 on crack surface (boundary indicator 3) and remaining boundaries will have zero neuman
    //std::cout << "Applying boundary conditions for phi is started" << std::endl;

    VectorTools::interpolate_boundary_values(phi_dof_handler,
                                             4,
                                             Functions::ConstantFunction<2>(1,1), 
                                             boundary_values
                                             ); //A mask that indicates which components of the solution vector should have the boundary condition applied
    MatrixTools::apply_boundary_values(boundary_values,
                                       phi_system_matrix,
                                       phi_solution,
                                       phi_system_rhs);

    //std::cout << "Applying boundary conditions for phi is finished" << std::endl;

//    std::cout << "Assembling for phi is finished" << std::endl; 

}


