//
// Created by narasimhan-swaminathan on 4/1/25.
//
#include "Elasticity.h"
void Elasticity::calculate_force(double disp)
{
    QGauss<1> face_quadrature_formula(fe.degree + 1);
    FEFaceValues<2> fe_face_values(fe,
                                   face_quadrature_formula,
                                   update_values | update_gradients |
                                   update_quadrature_points | update_JxW_values | update_normal_vectors);

    FEFaceValues<2> phi_fe_face_values(phi_fe,
                                   face_quadrature_formula,
                                   update_values | update_gradients |
                                   update_quadrature_points | update_JxW_values | update_normal_vectors);

    FEValues<2> fe_values(fe,
                          quadrature_formula,
                          update_values | update_gradients | update_JxW_values);

    FEValues<2> phi_fe_values(phi_fe,
                              quadrature_formula,
                              update_values | update_gradients | update_JxW_values);

    const unsigned int n_q_f_points = face_quadrature_formula.size();
    const FEValuesExtractors::Scalar u(0);
    const FEValuesExtractors::Scalar v(1);
    const FEValuesExtractors::Scalar phi(0);

    std::vector<double> u_val(n_q_f_points);
    std::vector<double> v_val(n_q_f_points);
    std::vector<double> phi_val(n_q_f_points);

    std::vector<Tensor<1,2>> u_grad(n_q_f_points);
    std::vector<Tensor<1,2>> v_grad(n_q_f_points);
    double force = 0;
    for (const auto &cell:dof_handler.active_cell_iterators()) {
        const DoFHandler<2>::active_cell_iterator cell2 = Triangulation<2>::active_cell_iterator(
                cell)->as_dof_handler_iterator(phi_dof_handler);
        fe_values.reinit(cell);
        phi_fe_values.reinit(cell2);
        for (unsigned int face_number = 0; face_number < GeometryInfo<2>::faces_per_cell; ++face_number) {
            if (cell->face(face_number)->boundary_id() == top_boundary_id) {
                fe_face_values.reinit(cell, face_number);
                phi_fe_face_values.reinit(cell2, face_number);
                fe_face_values[u].get_function_values(u_solution, u_val);
                fe_face_values[v].get_function_values(u_solution, v_val);
                phi_fe_face_values[phi].get_function_values(phi_solution, phi_val);
                fe_face_values[u].get_function_gradients(u_solution, u_grad);
                fe_face_values[v].get_function_gradients(u_solution, v_grad);
                for (unsigned int q = 0; q < n_q_f_points; ++q) {
                    double ux = u_grad[q][0];
                    double uy = u_grad[q][1];
                    double vx = v_grad[q][0];
                    double vy = v_grad[q][1];
                    double phi = phi_val[q];

                    double exx = ux;
                    double eyy = vy;
                    double exy = 0.5 * (uy + vx);

                    double sxy = 2 * mu * exy;
                    double syy = lambda * (exx+ eyy) + 2 * mu * eyy;
                    force += (sxy * fe_face_values.normal_vector(q)[0] +
                              syy * fe_face_values.normal_vector(q)[1]) * fe_face_values.JxW(q);
                }
            }
        }

    }
    applied_displacement= disp;
    force_data = force;  
}



