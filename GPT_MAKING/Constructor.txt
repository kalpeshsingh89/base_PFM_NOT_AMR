/**
* This class is the constructor for the Step6 class
*/

#include "Elasticity.h"

Elasticity::Elasticity()   // Constructor for initializing the objects
        :dof_handler(triangulation)
        ,phi_dof_handler(triangulation)
        ,fe(FE_Q<2>(1),2)
        ,phi_fe(FE_Q<2>(1),1)
        //, E(2.0e5)
        //, nu(0.3)
        , lambda (121.1538) // kN/mm^2
        , mu (80.7692)
        , Gc (2.7e-3)
        , lo (0.0075)
        ,top_boundary_id(2)
        , quadrature_formula(fe.degree + 1)

{}

