

#include "Elasticity.h"


void Elasticity::run()
{
    make_grid();
    set_up_qph();
    setup_system();
    double increment = 0;
    double increment1 = 1.0e-5;
    double increment2 = 1e-6;
    double tol = 1.0e-3;
    Vector<double> u_difference;
    Vector<double> phi_difference;
   // u_old_solution = u_solution;
    //phi_old_solution = phi_solution;


    std::ofstream file("force_displacement.txt");
    std::cout << "Writing Force-Displacement file" << std::endl;
    file << "Displacement\tForce" << std::endl;

    for (int i = 1; i <= 1500; i++)
    {

        if (i <= 500)
        {
        increment = increment + increment1;
        }
        else
        {
        increment = increment+increment2;
        }
        double boundary_value = increment;
        std::cout << " "<< std::endl;
        std::cout << "for the step: " << i << std::endl;
        std::cout << " "<< std::endl;

        double err = 1.0;
        unsigned int iter = 0;

        //Iterative loop for u and phi

        while (err > tol )
        {
            std::cout << "Iteration: " << iter << ", Error: " << err << std::endl;
            iter++;
            u_assemble_system(boundary_value);
            u_solve();
            u_new_solution = u_solution;
            update_qph();
            phi_assemble_system();
            phi_solve();
            phi_new_solution = phi_solution;
           // phi_constrains();

            u_difference = u_new_solution;
            phi_difference = phi_new_solution;
            u_difference -= u_old_solution;
            phi_difference -= phi_new_solution;
            double u_diff_norm = u_difference.l2_norm();
            double phi_diff_norm = phi_difference.l2_norm();
            double u_norm = u_new_solution.l2_norm();
            double phi_norm = phi_new_solution.l2_norm();
            double error_u = u_diff_norm/u_norm;
            double error_phi = phi_diff_norm/phi_norm;

            err = std::max(error_u, error_phi);



            // --- Update old solutions for next iteration ---
            u_old_solution = u_new_solution;
            phi_old_solution = phi_new_solution;


        } // while loop for converged solution ends

        u_solution = u_new_solution;
        phi_solution = phi_new_solution;

        calculate_force(boundary_value);

        // --- Save Displacement & Force Data ---
        file << boundary_value << "\t" << force_data << std::endl;

        if (i%10 ==0)
        {
           output_results("/home/vijay/OneDrive/Research/Coding/2_PhaseFiledFracture/Sir/output/solution_" + std::to_string(i) + ".vtu");
            
        }

    } // for loop ends
    file.close(); // Close the force-displacement file
} // run function


