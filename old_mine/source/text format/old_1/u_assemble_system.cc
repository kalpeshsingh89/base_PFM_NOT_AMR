

#include "Elasticity.h"


void Elasticity::u_assemble_system()
{
    std::cout << "Assembling for u is started" << std::endl;
//  Reinitialize the system matrix and RHS for each boundary condition
    u_system_matrix = 0;
    u_system_rhs = 0;

    QGauss<2> quadrature_formula(fe.degree + 1);
    FEValues<2> fe_values(fe,
                          quadrature_formula,
                          update_values | update_gradients | update_JxW_values);

    FEValues<2> phi_fe_values(phi_fe,
                          quadrature_formula,
                          update_values | update_gradients | update_JxW_values);


    const unsigned int dofs_per_cell = fe.n_dofs_per_cell();

    const unsigned int n_q_points = quadrature_formula.size();


    std::vector<double> gp_phi_solution(n_q_points);

    FullMatrix<double> cell_matrix(dofs_per_cell, dofs_per_cell);
    Vector<double>     cell_rhs(dofs_per_cell);

    std::vector<types::global_dof_index> local_dof_indices(dofs_per_cell);

    FEValuesExtractors::Scalar ux(0);
    FEValuesExtractors::Scalar uy(1);

    typename DoFHandler<2>::active_cell_iterator cell2 = phi_dof_handler.begin_active();

    for (const auto &cell : dof_handler.active_cell_iterators())
    {

        fe_values.reinit(cell);
        phi_fe_values.reinit(cell2);
        cell_matrix = 0;
        cell_rhs    = 0;

        phi_fe_values.get_function_values(phi_solution, gp_phi_solution);

        for (const unsigned int q_index : fe_values.quadrature_point_indices())
        {
            auto gp_phi = gp_phi_solution[q_index];

            for (const unsigned int i : fe_values.dof_indices())
            {

                
                // If it doesn't work out try the below code for getting gradients and also try using auto instead of double
                
                double N_wx_i_x = fe_values[ux].gradient(i, q_index)[0];
                double N_wx_i_y = fe_values[ux].gradient(i, q_index)[1];
                double N_wy_i_x = fe_values[uy].gradient(i, q_index)[0];
                double N_wy_i_y = fe_values[uy].gradient(i, q_index)[1];

                cell_rhs(i) += 0;


               for (const unsigned int j : fe_values.dof_indices())
                {

                    
                // If it doesn't work out try the below code for getting gradient and also use auto instead of double.
                    
                    double N_ux_j_x = fe_values[ux].gradient(j, q_index)[0];
                    double N_ux_j_y = fe_values[ux].gradient(j, q_index)[1];
                    double N_uy_j_x = fe_values[uy].gradient(j, q_index)[0];
                    double N_uy_j_y = fe_values[uy].gradient(j, q_index)[1];
                    

                   double  Aij = (lambda * N_wx_i_x * N_ux_j_x) + (mu * (N_wx_i_x*N_ux_j_x + N_wx_i_x*N_ux_j_x + N_wx_i_y*N_ux_j_y));
                   double  Bij = (lambda * N_wx_i_x * N_uy_j_y) + (mu * N_wx_i_y * N_uy_j_x);
                   double  Cij = (lambda * N_wy_i_y * N_ux_j_x) + ( mu * N_wy_i_x * N_ux_j_y );
                   double  Dij = (lambda * N_wy_i_y  * N_uy_j_y) + mu * ( N_wy_i_x*N_uy_j_x + N_wy_i_y*N_uy_j_y + N_wy_i_y*N_uy_j_y );

                   cell_matrix(i, j) += (((1-gp_phi)*(1-gp_phi)+0.000001)* ( Aij + Bij + Cij + Dij )) * fe_values.JxW(q_index);
                   //cell_matrix(i, j) += ( (1-(0))* ( Aij + Bij + Cij + Dij )) * fe_values.JxW(q_index);

                }
            }
        }
        cell->get_dof_indices(local_dof_indices);

        for (const unsigned int i : fe_values.dof_indices())
            for (const unsigned int j : fe_values.dof_indices())
                u_system_matrix.add(local_dof_indices[i],
                                  local_dof_indices[j],
                                  cell_matrix(i, j));

        for (const unsigned int i : fe_values.dof_indices())
            u_system_rhs(local_dof_indices[i]) += cell_rhs(i);

        ++cell2;
    }

    ComponentMask ux_mask = fe.component_mask(ux);
    ComponentMask uy_mask = fe.component_mask(uy);

    std::map<types::global_dof_index, double> boundary_values;

// Applying the vertical displacement on the top boundary(boundary indicator 2) of domain and remaining boundaries traction free
    std::cout << "Applying boundary conditions for u is started" << std::endl;
    std::cout << "  " << std::endl;
    VectorTools::interpolate_boundary_values(dof_handler,
                                             1,
                                             Functions::ZeroFunction<2>(2), // ConstantFunction<2 --> represents the dimension of the problem>(1 --> the constant function value, 2 --> no of components)
                                             boundary_values,
                                             ux_mask); //A mask that indicates which components of the solution vector should have the boundary condition applied

    VectorTools::interpolate_boundary_values(dof_handler,
                                             1,
                                             Functions::ZeroFunction<2>(2), // ConstantFunction<2 --> represents the dimension of the problem>(1 --> the constant function value, 2 --> no of components)
                                             boundary_values,
                                             uy_mask); //A mask that indicates which components of the solution vector should have the boundary condition applied


    VectorTools::interpolate_boundary_values(dof_handler,
                                             2,
                                             Functions::ConstantFunction<2>(1.0e-5,2), // ConstantFunction<2 --> represents the dimension of the problem>(1 --> the constant function value, 2 --> no of components)
                                             boundary_values,
                                             uy_mask); //A mask that indicates which components of the solution vector should have the boundary condition applied
    MatrixTools::apply_boundary_values(boundary_values,
                                       u_system_matrix,
                                       u_solution,
                                       u_system_rhs);

    std::cout << "Applying boundary conditions for u is finished" << std::endl;

    std::cout << "Assembling for u is finished" << std::endl;
    std::cout << "  " << std::endl;
}


