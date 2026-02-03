

#include "Elasticity.h"


void Elasticity::run()
{
    make_grid();
    std::cout << "make grid is finished" << std::endl;
    set_up_qph();
    std::cout << "setup qph is finished" << std::endl;
    setup_system();
    std::cout << "setup system is finished" << std::endl;
    for (int i = 1; i <= 600; i++)
    {
        std::cout << "for the iteration: " << i << std::endl;
        u_assemble_system();
        u_solve();
        u_new_solution = u_solution;                                                                    // ✅ correct

        
        if (i%10 == 0) {
            u_output_results("../output/u_new_solution_" + std::to_string(i) + ".vtu");
        }
        
        update_qph();
        phi_assemble_system();
        phi_solve();
        
        if (i%10 ==0) {
            phi_output_results("../output/phi_solve_" + std::to_string(i) + ".vtu");
        }
    }

    
}

