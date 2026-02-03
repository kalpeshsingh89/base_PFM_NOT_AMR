// Gmsh project created on Wed Jan  1 22:56:31 2025
//+
Point(1) = {0, 0, 0, 1.0};
//+
Point(2) = {0.5, 0, 0, 1.0};
//+
Point(3) = {1, 0, 0, 1.0};
//+
Point(4) = {1, 0.5, 0, 1.0};
//+
Point(5) = {1, 1, 0, 1.0};
//+
Point(6) = {0.5, 1, 0, 1.0};
//+
Point(7) = {0, 1, 0, 1.0};
//+
Point(8) = {0, 0.501, 0, 1.0};
//+
Point(9) = {0.5, 0.5, 0, 1};
//+
Point(10) = {0, 0.499, 0, 1.0};
//+


//+
Line(1) = {1, 2};
//+
Line(2) = {2, 3};
//+
Line(3) = {3, 4};
//+
Line(4) = {4, 5};
//+
Line(5) = {5, 6};
//+
Line(6) = {6, 7};
//+
Line(7) = {7, 8};
//+
Line(8) = {8, 9};
//+
Line(9) = {9, 10};
//+
Line(10) = {9, 6};
//+
Line(11) = {9, 2};
//+
Line(12) = {9, 4};
//+
Line(13) = {10, 1};
//+
Curve Loop(1) = {13, 1, -11, 9};
//+
Plane Surface(1) = {1};
//+
Curve Loop(2) = {2, 3, -12, 11};
//+
Plane Surface(2) = {2};
//+
Curve Loop(3) = {12, 4, 5, -10};
//+
Plane Surface(3) = {3};
//+
Curve Loop(4) = {6, 7, 8, 10};
//+
Plane Surface(4) = {4};
//+
// Creates a physical surface.  The expression list on the right hand side is the list
// of elementary surfaces created above.  This is what makes our mesh 2D.

Physical Surface(2) = {1, 2, 3, 4};

//---------------------------------------------------------------------------
// This section describes the physical IDs of certain objects.

// Assign boundary ID of 0 to outer boundary

Physical Curve("bottom", 1) = {1, 2};

Physical Curve("Top", 2) = {5, 6};

Physical Curve("Sides", 3) = {3, 4, 7, 13};



Physical Curve("notch_surface", 4) = {8,9};






//Physical Curve("bottom", 0) = {1, 2, 3, 4, 5, 6, 7, 13};

// Assign boundary ID of 1 crack surface

//Physical Curve(1) = {8,9};

//+
Transfinite Surface {1} = {9, 10, 2, 1};
//+
Transfinite Curve {9, 13, 1, 11} = 375 Using Progression 1;
//+
Transfinite Surface {4} = {9, 8, 6, 7};
//+
Transfinite Curve {6, 7, 10, 8} = 375 Using Progression 1;
//+
Transfinite Surface {3} = {6, 9, 4, 5};
//+
Transfinite Curve {5, 10, 12, 4} = 375 Using Progression 1;
//+
Transfinite Surface {2} = {9, 4, 3, 2};
//+
Transfinite Curve {12, 11, 2, 3} = 375 Using Progression 1;
