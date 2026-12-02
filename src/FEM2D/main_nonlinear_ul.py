# ******************************************************************************
# *                                                                            *
# *        MAE 5036 - Advanced Computational Solid Mechanics II                *
# *                                                                            *
# *                  2D Q4 Updated Lagrangian weak form                        *
# *                     JIARUI WANG, ZIHAN WANG                                *
# *                         Copyright (c) 2026                                 *
# *                                                                            *
# ******************************************************************************


from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import fem2d_lib as fem2d
from FEM2D.fem2d_input_decks import problem_settings


# Problem settings live in fem2d_problem_lib.py; see PROBLEM_SETTINGS_EXAMPLES.md for templates.
# 1. Choose the problem and material.



active_problem = 'nonlinear_shear'
settings = problem_settings[active_problem]


material_type = settings['material_properties'][0]
if material_type == 'neohookean':
    E, nu = settings['material_properties'][1:]
else:
    E, nu = settings['material_properties']

number_gauss_points= settings['integration_order']

plane_problem_type = settings['2d_problem_type']

has_analytical = 'solution' in settings

if has_analytical:
    exact = settings['solution'](
        *settings['model_characteristics'], E, nu, plane_problem_type
    )
    body_force = exact.body_force
else:
    exact = None
    body_force_value = np.array(settings.get('body_force', (0.0, 0.0)))
    def body_force(x, y):
        return body_force_value
    

input_directory = Path(__file__).resolve().parent / 'Inputs'
output_directory = (
    Path(__file__).resolve().parent
    / f"Results_2d_{active_problem}_{Path(settings['mesh_file']).stem}"
)
output_directory.mkdir(exist_ok=True)


# 2. Build the constitutive matrix and Gauss rule.
D_mat = fem2d.get_elasticity_matrix(E, nu, plane_problem_type)
gauss_points, gauss_weights = fem2d.get_gauss_integration_points(
    number_gauss_points
)


# 3. Read the selected LS-DYNA keyword mesh and its named boundary sets.
total_nodes, coords, total_element, elements, boundary_connect, nodeset_list = (
    fem2d.read_lsdyna_k(input_directory / settings['mesh_file'])
)
fix_nodes = fem2d.get_fixnodes_from_sets(
    nodeset_list, settings['dirichlet'], coords, exact,
    settings.get('dirichlet_values')
)

# 4. Incremental Updated Lagrangian solve.
initial_coords = coords.copy()
U = np.zeros(2 * total_nodes)

mu = E / (2.0 * (1.0 + nu))
lam = E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu))
material_props = {
    'type': 'neo_hookean',
    'lambda': lam,
    'mu': mu,
}

pseudo_time = settings['pesudo time']
pseudo_steps = settings['pesudo step']
dt = pseudo_time / pseudo_steps
max_iterations = settings.get('max_iterations', 30)
tolerance = 1e-8

fixed_nodes = fix_nodes[0].astype(int)
fixed_components = fix_nodes[1].astype(int)
fixed_dofs = 2 * fixed_nodes + fixed_components
final_prescribed_U = fix_nodes[2].copy()
free_dofs = np.setdiff1d(np.arange(U.size), fixed_dofs)

history_path = output_directory / f'history_{pseudo_steps}_steps.csv'
fem2d.initialize_ul_history(history_path)

frame_steps = np.rint(np.linspace(0, pseudo_steps, 30)).astype(int)
frame_directory = TemporaryDirectory(prefix='ul_mesh_')
frame_path = Path(frame_directory.name)
np.save(frame_path / '0.npy', initial_coords)

for step in range(1, pseudo_steps + 1):
    t = step * dt
    load_factor = step / pseudo_steps
    print(f"Pseudo step {step}/{pseudo_steps}, t = {t:.6g}")

    # Set this step's prescribed total displacements.
    U[fixed_dofs] = load_factor * final_prescribed_U

    for iteration in range(max_iterations):
        coords = initial_coords + U.reshape(-1, 2)

        # Body force and prescribed traction in the current configuration.
        fext = fem2d.get_fext_updated_lagrangian(
            total_nodes, coords, total_element, elements,
            gauss_points, gauss_weights, body_force,
        )
        fext = fem2d.apply_traction_boundary_conditions(
            fext, coords, boundary_connect, nodeset_list,
            settings.get('traction', {}),
            settings.get('traction_values'),
            gauss_points, gauss_weights, exact,
        )
        fext *= load_factor

        K, fint = fem2d.get_K_fint_updated_lagrangian(
            total_nodes, coords, initial_coords, total_element, elements,
            material_props, gauss_points, gauss_weights, body_force,
        )

        RHS = fext - fint
        RHS_free = RHS[free_dofs]

        if np.linalg.norm(RHS_free) < tolerance:
            print(f"  Converged after {iteration} corrections")
            break

        K_free = K[np.ix_(free_dofs, free_dofs)]
        dU_free = np.linalg.solve(K_free, RHS_free)
        U[free_dofs] += dU_free
        print(f"  Residual norm after {iteration} corrections: {np.linalg.norm(RHS_free)}")
    else:
        raise RuntimeError(f"Newton iteration failed at step {step}")

    fem2d.append_ul_history(
        history_path, t, initial_coords, coords, elements[0], gauss_points[0],
        mu, lam, iteration, np.linalg.norm(RHS_free),
    )
    if step in frame_steps:
        np.save(frame_path / f'{step}.npy', coords)

fem2d.write_ul_mesh_outputs(
    initial_coords, elements, frame_path, frame_steps, dt, output_directory,
)
frame_directory.cleanup()
