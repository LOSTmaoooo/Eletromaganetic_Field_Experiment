/*
 * BuildSubmarineMagneticModel.java
 *
 * Automated COMSOL Multiphysics (AC/DC Module) 3D Model Generator for Topic 6:
 * "Submarine Spatial Magnetic Field Distribution Research Based on Spheroidal Shell & FEM"
 *
 * Usage in COMSOL Multiphysics 5.6 / 6.x:
 *   1. Compile via CLI:  comsolcompile BuildSubmarineMagneticModel.java
 *   2. Open the generated `BuildSubmarineMagneticModel.class` in COMSOL GUI (File -> Open),
 *      OR run headless:  comsol batch -inputfile BuildSubmarineMagneticModel.class -outputfile submarine_spheroidal_mfnc.mph
 */

import com.comsol.model.*;
import com.comsol.model.util.*;

public class BuildSubmarineMagneticModel {

    public static Model run() {
        Model model = ModelUtil.create("Model");
        model.label("Submarine_Spheroidal_Shell_Magnetic_Field.mph");

        // 1. Global Parameters (strictly synchronized with configs/default_params.yaml)
        model.param().set("a2", "40.0[m]", "Outer prolate spheroid semi-major axis");
        model.param().set("b2", "4.5[m]", "Outer prolate spheroid semi-minor axis");
        model.param().set("d_shell", "0.04[m]", "Equatorial hull steel thickness");
        model.param().set("mu_r_hull", "200", "Relative permeability of ferromagnetic hull");
        model.param().set("B0_tot", "50000[nT]", "Total geomagnetic field intensity");
        model.param().set("I_inc", "45[deg]", "Geomagnetic inclination angle");
        model.param().set("psi_head", "45[deg]", "Submarine heading angle (0=North, 90=East)");

        model.param().set("Bx0", "B0_tot*cos(I_inc)*cos(psi_head)", "Ship-frame longitudinal background B");
        model.param().set("By0", "-B0_tot*cos(I_inc)*sin(psi_head)", "Ship-frame transverse background B");
        model.param().set("Bz0", "B0_tot*sin(I_inc)", "Ship-frame vertical downward background B");

        // 2. 3D Component & Geometry
        model.component().create("comp1", true);
        model.component("comp1").geom().create("geom1", 3);

        // Exterior truncation sphere with 20 m outer spherical layer for Infinite Element Domain
        model.component("comp1").geom("geom1").create("sph1", "Sphere");
        model.component("comp1").geom("geom1").feature("sph1").set("r", "140[m]");
        model.component("comp1").geom("geom1").feature("sph1").set("layer", new String[]{"20[m]"});
        model.component("comp1").geom("geom1").feature("sph1").label("Truncation Domain & Infinite Element Layer");

        // Outer submarine prolate spheroid surface (x: major axis a2, y & z: minor axes b2)
        model.component("comp1").geom("geom1").create("elp1", "Ellipsoid");
        model.component("comp1").geom("geom1").feature("elp1").set("semiaxes", new String[]{"a2", "b2", "b2"});
        model.component("comp1").geom("geom1").feature("elp1").label("Submarine Spheroidal Hull");

        model.component("comp1").geom("geom1").run();

        // Named Selections for robust boundary / domain assignment
        model.component("comp1").selection().create("sel_hull_surf", "Ball");
        model.component("comp1").selection("sel_hull_surf").set("entitydim", 2);
        // Alternatively use Box/Explicit selection on elp1 boundaries in GUI

        // 3. Materials (Water / Air & Hull Steel)
        model.component("comp1").material().create("mat_water", "Common");
        model.component("comp1").material("mat_water").label("Seawater / Air (mu_r = 1)");
        model.component("comp1").material("mat_water").propertyGroup("def").set("relpermeability", new String[]{"1"});

        // 4. Physics: Magnetic Fields, No Currents (mfnc) with Reduced Field formulation
        model.component("comp1").physics().create("mfnc", "MagnetostaticsNoCurrents", "geom1");
        model.component("comp1").physics("mfnc").prop("BackgroundField").set("SolveFor", "ReducedField");
        model.component("comp1").physics("mfnc").prop("BackgroundField").set(
            "Bb", new String[]{"Bx0", "By0", "Bz0"}
        );

        // Zero Magnetic Scalar Potential point constraint on outer boundary to fix gauge
        model.component("comp1").physics("mfnc").create("zmp1", "ZeroMagneticScalarPotential", 0);
        model.component("comp1").physics("mfnc").feature("zmp1").selection().set(new int[]{1});

        // Magnetic Shielding Thin-Shell Boundary Condition (apply to Ellipsoid hull boundaries)
        model.component("comp1").physics("mfnc").create("ms1", "MagneticShielding", 2);
        model.component("comp1").physics("mfnc").feature("ms1").set("ds", "d_shell");
        model.component("comp1").physics("mfnc").feature("ms1").set("mur_mat", "userdef");
        model.component("comp1").physics("mfnc").feature("ms1").set("mur", new String[]{"mu_r_hull", "0", "0", "0", "mu_r_hull", "0", "0", "0", "mu_r_hull"});

        // 5. Mesh: Refined surface triangles on submarine hull + 3D tetrahedral domain mesh
        model.component("comp1").mesh().create("mesh1");
        model.component("comp1").mesh("mesh1").autoMeshSize(3); // Finer preset
        model.component("comp1").mesh("mesh1").run();

        // 6. Stationary Study & 3D Cut-Line Dataset for Keel Survey Line (z = 9.0 m)
        model.study().create("std1");
        model.study("std1").create("stat", "Stationary");

        model.result().dataset().create("cln_keel", "CutLine3D");
        model.result().dataset("cln_keel").set("genpoints", new String[][]{{"-80[m]", "0[m]", "9[m]"}, {"80[m]", "0[m]", "9[m]"}});
        model.result().dataset("cln_keel").label("Keel Longitudinal Survey Line (z = 9 m)");

        return model;
    }

    public static void main(String[] args) {
        run();
    }
}
