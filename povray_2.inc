// created with OrbVista by Dr. Tobias Schulz
// MO Cube Object Object: #include "povray_2.inc" into povray
//use "object{povray_2}" in code
//declare Variables
#declare trans = 0.66; //Mesh Transparency
#declare color_pos = rgb <0.886, 0.251, 0.251>;
#declare color_neg = rgb <0.149, 0.733, 0.824>;
// Pre-defined Finishes
#declare Fin_Std      = finish { phong 0.3 ambient 0.2 diffuse 0.6 }
#declare Fin_Glassy   = finish { phong 0.9 specular 0.8 reflection 0.1 roughness 0.001 }
#declare Fin_Metallic = finish { phong 0.5 metallic 0.7 brilliance 2.0 diffuse 0.3 }
#declare Fin_Matte    = finish { phong 0.0 ambient 0.1 diffuse 0.8 }
#declare OrbFinish = Fin_Glassy; 
//
        //
// ---- Atom and Bond Section
//transparency
#declare trans_bd = 0;
#declare trans_atom = 0;
//atom radius
#declare atom_rad_h = 0.24;
#declare atom_rad_2 = 0.35;
#declare atom_rad_3 = 0.42;
#declare atom_rad_def = 0.5;
#declare bond_rad = 0.08;
// predefined finishes:
#declare Fin_Glassy   = finish { phong 0.9 specular 0.8 reflection 0.1 roughness 0.001 }
#declare Fin_Metallic = finish { phong 0.5 metallic 0.7 brilliance 2.0 diffuse 0.3 }
#declare Fin_Matte    = finish { phong 0.0 ambient 0.1 diffuse 0.8 }
// Define Bond Finishes
#declare Fin_Bd_Std = finish { phong 0.2 ambient 0.2 }
// Select bond Finish
#declare BdFinish = Fin_Bd_Std;
// Definde Atom finishes
#declare Fin_Atom_Std = finish { phong 0.6 specular 0.4 ambient 0.2 }
// select Atom Finish
#declare AtomFinish = Fin_Atom_Std;
        #declare AtomsGroup = union {
  sphere { <0.0481, 0.0000, -0.0371>, atom_rad_2
    pigment { color rgb <.3,.3,.3> filter trans_atom }
    finish { AtomFinish }
  }
  sphere { <-0.0623, -0.0000, 1.3423>, atom_rad_2
    pigment { color rgb <1,0,0> filter trans_atom }
    finish { AtomFinish }
  }
  sphere { <1.1574, -0.0000, -0.5898>, atom_rad_2
    pigment { color rgb <1,0,0> filter trans_atom }
    finish { AtomFinish }
  }
  sphere { <0.8339, -0.0001, 1.7412>, atom_rad_h
    pigment { color rgb <1,1,1> filter trans_atom }
    finish { AtomFinish }
  }
  sphere { <-1.2569, 0.0000, -0.7266>, atom_rad_2
    pigment { color rgb <.3,.3,.3> filter trans_atom }
    finish { AtomFinish }
  }
  sphere { <-2.4715, 0.0000, -0.0184>, atom_rad_2
    pigment { color rgb <.3,.3,.3> filter trans_atom }
    finish { AtomFinish }
  }
  sphere { <-3.6816, 0.0000, -0.7166>, atom_rad_2
    pigment { color rgb <.3,.3,.3> filter trans_atom }
    finish { AtomFinish }
  }
  sphere { <-3.6855, -0.0000, -2.1179>, atom_rad_2
    pigment { color rgb <.3,.3,.3> filter trans_atom }
    finish { AtomFinish }
  }
  sphere { <-2.4752, -0.0000, -2.8250>, atom_rad_2
    pigment { color rgb <.3,.3,.3> filter trans_atom }
    finish { AtomFinish }
  }
  sphere { <-1.2631, 0.0000, -2.1327>, atom_rad_2
    pigment { color rgb <.3,.3,.3> filter trans_atom }
    finish { AtomFinish }
  }
  sphere { <-2.4555, 0.0000, 1.0646>, atom_rad_h
    pigment { color rgb <1,1,1> filter trans_atom }
    finish { AtomFinish }
  }
  sphere { <-4.6195, -0.0000, -0.1705>, atom_rad_h
    pigment { color rgb <1,1,1> filter trans_atom }
    finish { AtomFinish }
  }
  sphere { <-4.6279, -0.0000, -2.6571>, atom_rad_h
    pigment { color rgb <1,1,1> filter trans_atom }
    finish { AtomFinish }
  }
  sphere { <-2.6905, 0.2121, -3.7002>, atom_rad_h
    pigment { color rgb <1,1,1> filter trans_atom }
    finish { AtomFinish }
  }
  sphere { <-0.3151, 0.0000, -2.6592>, atom_rad_h
    pigment { color rgb <1,1,1> filter trans_atom }
    finish { AtomFinish }
  }
}
#declare BondsGroup = union {
  cylinder { <0.0481, 0.0000, -0.0371>, <-0.0623, -0.0000, 1.3423>, bond_rad
    pigment { color rgb <0.7, 0.7, 0.7> filter trans_bd }
    finish { BdFinish }
  }
  cylinder { <0.0481, 0.0000, -0.0371>, <1.1574, -0.0000, -0.5898>, bond_rad
    pigment { color rgb <0.7, 0.7, 0.7> filter trans_bd }
    finish { BdFinish }
  }
  cylinder { <0.0481, 0.0000, -0.0371>, <-1.2569, 0.0000, -0.7266>, bond_rad
    pigment { color rgb <0.7, 0.7, 0.7> filter trans_bd }
    finish { BdFinish }
  }
  cylinder { <-0.0623, -0.0000, 1.3423>, <0.8339, -0.0001, 1.7412>, bond_rad
    pigment { color rgb <0.7, 0.7, 0.7> filter trans_bd }
    finish { BdFinish }
  }
  cylinder { <-1.2569, 0.0000, -0.7266>, <-2.4715, 0.0000, -0.0184>, bond_rad
    pigment { color rgb <0.7, 0.7, 0.7> filter trans_bd }
    finish { BdFinish }
  }
  cylinder { <-1.2569, 0.0000, -0.7266>, <-1.2631, 0.0000, -2.1327>, bond_rad
    pigment { color rgb <0.7, 0.7, 0.7> filter trans_bd }
    finish { BdFinish }
  }
  cylinder { <-2.4715, 0.0000, -0.0184>, <-3.6816, 0.0000, -0.7166>, bond_rad
    pigment { color rgb <0.7, 0.7, 0.7> filter trans_bd }
    finish { BdFinish }
  }
  cylinder { <-2.4715, 0.0000, -0.0184>, <-2.4555, 0.0000, 1.0646>, bond_rad
    pigment { color rgb <0.7, 0.7, 0.7> filter trans_bd }
    finish { BdFinish }
  }
  cylinder { <-3.6816, 0.0000, -0.7166>, <-3.6855, -0.0000, -2.1179>, bond_rad
    pigment { color rgb <0.7, 0.7, 0.7> filter trans_bd }
    finish { BdFinish }
  }
  cylinder { <-3.6816, 0.0000, -0.7166>, <-4.6195, -0.0000, -0.1705>, bond_rad
    pigment { color rgb <0.7, 0.7, 0.7> filter trans_bd }
    finish { BdFinish }
  }
  cylinder { <-3.6855, -0.0000, -2.1179>, <-2.4752, -0.0000, -2.8250>, bond_rad
    pigment { color rgb <0.7, 0.7, 0.7> filter trans_bd }
    finish { BdFinish }
  }
  cylinder { <-3.6855, -0.0000, -2.1179>, <-4.6279, -0.0000, -2.6571>, bond_rad
    pigment { color rgb <0.7, 0.7, 0.7> filter trans_bd }
    finish { BdFinish }
  }
  cylinder { <-2.4752, -0.0000, -2.8250>, <-1.2631, 0.0000, -2.1327>, bond_rad
    pigment { color rgb <0.7, 0.7, 0.7> filter trans_bd }
    finish { BdFinish }
  }
  cylinder { <-2.4752, -0.0000, -2.8250>, <-2.6905, 0.2121, -3.7002>, bond_rad
    pigment { color rgb <0.7, 0.7, 0.7> filter trans_bd }
    finish { BdFinish }
  }
  cylinder { <-1.2631, 0.0000, -2.1327>, <-0.3151, 0.0000, -2.6592>, bond_rad
    pigment { color rgb <0.7, 0.7, 0.7> filter trans_bd }
    finish { BdFinish }
  }
}
// Combine Atoms, Bonds and Mesh 
#declare povray_2 = union {
    object {AtomsGroup}
    object {BondsGroup}
}
        