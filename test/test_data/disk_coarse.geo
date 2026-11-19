// coarse disk (radius 0.5) for the coupled FSI tests
SetFactory("OpenCASCADE");
Disk(1) = {0, 0, 0, 0.5};
Physical Curve("Wall") = {1};
Physical Surface("Solid") = {1};
Mesh.CharacteristicLengthMax = 0.06;
Mesh.ElementOrder = 1;
