

#include "stress_post_processor.h"
//#include "sed_data_post_processor.h"
#include "vector_post_processor.h"

#include "Elasticity.h"


void Elasticity::u_output_results(const std::string &filename) const
{

    //StressPostProcessor stress_tensor;
    //SEDDataPostProcessor sed_data_post_processor;
    //VectorPostProcessor solution1;

    std::cout << "output  for u is started" << std::endl;

    DataOut<2> data_out;
    data_out.attach_dof_handler(dof_handler);


    std::vector<std::string> u_new_solution_names;
    u_new_solution_names.emplace_back("x_displacement");
    u_new_solution_names.emplace_back("y_displacement");
    data_out.add_data_vector(u_new_solution, u_new_solution_names);
    //data_out.add_data_vector(u_new_solution,stress_tensor);
    //data_out.add_data_vector(u_new_solution,sed_data_post_processor);
   // data_out.add_data_vector(u_new_solution,solution1);

    data_out.build_patches();
    std::ofstream output(filename);
    AssertThrow(output,
            ExcMessage("Cannot open u output file: " + filename));
            
    data_out.write_vtu(output);


    std::cout << "output  for u is finished" << std::endl;
}

