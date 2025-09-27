import numpy as np
import matplotlib.pyplot as plt
import dolfinx
from mpi4py import MPI
from petsc4py import PETSc
import ufl
from dolfinx import fem, mesh
from dolfinx.fem.petsc import LinearProblem
from Bio.PDB import PDBParser
import os
import sys

class ChannelPNPSimulator:
    """
    Combined PNP simulator for comparing ion channel conductance
    between unbound and drug-bound states
    """
    
    def __init__(self):
        # Physical constants
        self.epsilon = 80 * 8.85e-12  # Relative permittivity * vacuum permittivity
        self.z = 2  # Valence of calcium ions
        self.D = 7.92e-10  # Diffusion coefficient (m²/s)
        self.kT_q = 0.0257  # Thermal voltage at room temperature (V)
        
        # Simulation parameters
        self.num_bins = 100
        self.n_elements = 100
        self.phi_left = 0.0  # Left boundary potential (V)
        self.phi_right = 0.1  # Right boundary potential (V)
        self.c_left = 1000.0  # Left boundary concentration (mM)
        self.c_right = 100.0  # Right boundary concentration (mM)
        
        # Storage for results
        self.results = {}
        
    def read_charges(self, filename):
        """Read partial charges from topology file"""
        charges = {}
        if not os.path.exists(filename):
            raise FileNotFoundError(f"Topology file {filename} not found")
            
        with open(filename, 'r') as f:
            for line in f:
                if line.strip() and not line.startswith(';'):
                    parts = line.split()
                    if len(parts) >= 2:
                        atom_name = parts[0]
                        try:
                            charge = float(parts[1])
                            charges[atom_name] = charge
                        except ValueError:
                            continue
        return charges
    
    def extract_charge_density(self, pdb_file, charge_file, state_name):
        """Extract charge density from PDB and topology files"""
        print(f"\n📊 Processing {state_name} state...")
        
        if not os.path.exists(pdb_file):
            raise FileNotFoundError(f"PDB file {pdb_file} not found")
        if not os.path.exists(charge_file):
            raise FileNotFoundError(f"Charge file {charge_file} not found")
        
        # Read charges
        charges_dict = self.read_charges(charge_file)
        print(f"   Loaded {len(charges_dict)} charge assignments")
        
        # Parse PDB file
        parser = PDBParser(QUIET=True)
        structure = parser.get_structure("channel", pdb_file)
        
        x_positions, atom_charges = [], []
        for atom in structure.get_atoms():
            if atom.get_name() in charges_dict:
                x_positions.append(atom.coord[0] * 1e-10)  # Convert Å to m
                atom_charges.append(charges_dict[atom.get_name()])
        
        if len(x_positions) == 0:
            raise ValueError(f"No matching atoms found between PDB and topology files for {state_name}")
        
        x_positions = np.array(x_positions)
        atom_charges = np.array(atom_charges)
        
        print(f"   Found {len(x_positions)} atoms with charges")
        print(f"   Position range: {x_positions.min()*1e9:.2f} to {x_positions.max()*1e9:.2f} nm")
        print(f"   Total charge: {atom_charges.sum():.3f} e")
        
        # Determine domain length
        domain_length = x_positions.max() - x_positions.min()
        x_min = x_positions.min()
        
        # Calculate charge density
        bins = np.linspace(x_min, x_positions.max(), self.num_bins + 1)
        charge_density, _ = np.histogram(x_positions, bins=bins, weights=atom_charges)
        
        bin_centers = 0.5 * (bins[:-1] + bins[1:])
        bin_volume = (bins[1] - bins[0])  # Assume unit cross-section
        charge_density /= bin_volume
        
        # Store results
        self.results[state_name] = {
            'positions': bin_centers,
            'charge_density': charge_density,
            'domain_length': domain_length,
            'x_min': x_min,
            'x_max': x_positions.max(),
            'total_charge': atom_charges.sum(),
            'atom_count': len(x_positions)
        }
        
        # Save individual charge density file
        output_file = f"charge_density_{state_name.lower()}.txt"
        np.savetxt(output_file,
                   np.vstack((bin_centers, charge_density)).T,
                   header="Position(m) ChargeDensity(C/m^3)")
        print(f"   Saved charge density to {output_file}")
        
        return bin_centers, charge_density, x_min, x_positions.max()
    
    def solve_pnp(self, positions, charge_density_values, x_min, x_max, state_name):
        """Solve Poisson-Nernst-Planck equations for given charge density"""
        print(f"\n🧮 Solving PNP equations for {state_name} state...")
        
        # Create mesh
        domain = mesh.create_interval(MPI.COMM_WORLD, self.n_elements, [x_min, x_max])
        V = fem.functionspace(domain, ("Lagrange", 1))
        
        print(f"   Mesh: {self.n_elements} elements, {V.dofmap.index_map.size_global} DOFs")
        
        # Interpolate charge density
        def charge_density_expr(x):
            """Interpolate charge density values at mesh points"""
            result = np.zeros_like(x[0])
            for i, xi in enumerate(x[0]):
                idx = np.searchsorted(positions, xi)
                if idx == 0:
                    result[i] = charge_density_values[0]
                elif idx >= len(positions):
                    result[i] = charge_density_values[-1]
                else:
                    # Linear interpolation
                    x0, x1 = positions[idx-1], positions[idx]
                    y0, y1 = charge_density_values[idx-1], charge_density_values[idx]
                    result[i] = y0 + (y1 - y0) * (xi - x0) / (x1 - x0)
            return result
        
        charge_density = fem.Function(V)
        charge_density.interpolate(charge_density_expr)
        
        # Define boundary conditions
        def boundary_left(x):
            return np.isclose(x[0], x_min, atol=1e-12)
        
        def boundary_right(x):
            return np.isclose(x[0], x_max, atol=1e-12)
        
        boundary_dofs_left = fem.locate_dofs_geometrical(V, boundary_left)
        boundary_dofs_right = fem.locate_dofs_geometrical(V, boundary_right)
        
        if len(boundary_dofs_left) == 0 or len(boundary_dofs_right) == 0:
            raise ValueError(f"No boundary DOFs found for {state_name}")
        
        # Solve Poisson equation
        phi = ufl.TrialFunction(V)
        v = ufl.TestFunction(V)
        
        bc_phi_left = fem.dirichletbc(PETSc.ScalarType(self.phi_left), boundary_dofs_left, V)
        bc_phi_right = fem.dirichletbc(PETSc.ScalarType(self.phi_right), boundary_dofs_right, V)
        
        a_phi = self.epsilon * ufl.dot(ufl.grad(phi), ufl.grad(v)) * ufl.dx
        L_phi = -charge_density * v * ufl.dx
        
        problem_phi = LinearProblem(a_phi, L_phi, bcs=[bc_phi_left, bc_phi_right])
        phi_sol = problem_phi.solve()
        
        print(f"   ✓ Poisson equation solved")
        
        # Solve Nernst-Planck equation
        c = ufl.TrialFunction(V)
        w = ufl.TestFunction(V)
        
        c_ref = (self.c_left + self.c_right) / 2  # Reference concentration
        
        a_c = self.D * ufl.dot(ufl.grad(c), ufl.grad(w)) * ufl.dx
        L_c = -(self.D * self.z * c_ref / self.kT_q) * ufl.dot(ufl.grad(phi_sol), ufl.grad(w)) * ufl.dx
        
        bc_c_left = fem.dirichletbc(PETSc.ScalarType(self.c_left), boundary_dofs_left, V)
        bc_c_right = fem.dirichletbc(PETSc.ScalarType(self.c_right), boundary_dofs_right, V)
        
        problem_c = LinearProblem(a_c, L_c, bcs=[bc_c_left, bc_c_right])
        c_sol = problem_c.solve()
        
        print(f"   ✓ Nernst-Planck equation solved")
        
        # Extract results
        x_coords = V.tabulate_dof_coordinates()[:, 0]
        sort_indices = np.argsort(x_coords)
        x_sorted = x_coords[sort_indices]
        phi_sorted = phi_sol.x.array[sort_indices]
        c_sorted = c_sol.x.array[sort_indices]
        charge_vals = charge_density.x.array[sort_indices]
        
        # Calculate derived quantities
        phi_gradient = np.gradient(phi_sorted, x_sorted)
        c_gradient = np.gradient(c_sorted, x_sorted)
        E_field = -phi_gradient
        
        # Calculate ion flux components
        diffusion_flux = -self.D * c_gradient
        migration_flux = -self.D * self.z * c_sorted * phi_gradient / self.kT_q
        total_flux = diffusion_flux + migration_flux
        
        # Calculate conductance (simplified)
        # Conductance = I / V, where I is proportional to total flux
        avg_flux = np.mean(np.abs(total_flux))
        voltage_drop = self.phi_right - self.phi_left
        conductance = avg_flux / voltage_drop if voltage_drop != 0 else 0
        
        # Store results
        self.results[state_name].update({
            'x_coords': x_sorted,
            'potential': phi_sorted,
            'concentration': c_sorted,
            'charge_density_mesh': charge_vals,
            'electric_field': E_field,
            'diffusion_flux': diffusion_flux,
            'migration_flux': migration_flux,
            'total_flux': total_flux,
            'conductance': conductance,
            'max_potential': phi_sorted.max(),
            'min_potential': phi_sorted.min(),
            'max_concentration': c_sorted.max(),
            'min_concentration': c_sorted.min(),
            'max_E_field': np.abs(E_field).max()
        })
        
        print(f"   📈 Key results:")
        print(f"      Potential range: {phi_sorted.min():.4f} to {phi_sorted.max():.4f} V")
        print(f"      Concentration range: {c_sorted.min():.1f} to {c_sorted.max():.1f} mM")
        print(f"      Max E-field: {np.abs(E_field).max()*1e-6:.2f} MV/m")
        print(f"      Conductance: {conductance:.2e} relative units")
        
        return x_sorted, phi_sorted, c_sorted
    
    def save_results(self):
        """Save numerical results to files"""
        print(f"\n💾 Saving results...")
        
        for state_name, data in self.results.items():
            filename = f"results_{state_name.lower()}.txt"
            with open(filename, "w") as f:
                f.write("Position(m)\tPotential(V)\tConcentration(mM)\tChargeDensity(C/m³)\tElectricField(V/m)\tTotalFlux(mol/(m²·s))\n")
                for i in range(len(data['x_coords'])):
                    f.write(f"{data['x_coords'][i]:.6e}\t{data['potential'][i]:.6e}\t"
                           f"{data['concentration'][i]:.6e}\t{data['charge_density_mesh'][i]:.6e}\t"
                           f"{data['electric_field'][i]:.6e}\t{data['total_flux'][i]:.6e}\n")
            print(f"   Saved {state_name} results to {filename}")
        
        # Save comparison summary
        if len(self.results) >= 2:
            state_names = list(self.results.keys())
            with open("comparison_summary.txt", "w") as f:
                f.write("CHANNEL CONDUCTANCE COMPARISON SUMMARY\n")
                f.write("="*50 + "\n\n")
                
                for state in state_names:
                    data = self.results[state]
                    f.write(f"{state.upper()} STATE:\n")
                    f.write(f"  Total charge: {data['total_charge']:.3f} e\n")
                    f.write(f"  Atom count: {data['atom_count']}\n")
                    f.write(f"  Domain length: {data['domain_length']*1e9:.2f} nm\n")
                    f.write(f"  Potential range: {data['min_potential']:.4f} to {data['max_potential']:.4f} V\n")
                    f.write(f"  Concentration range: {data['min_concentration']:.1f} to {data['max_concentration']:.1f} mM\n")
                    f.write(f"  Max E-field: {data['max_E_field']*1e-6:.2f} MV/m\n")
                    f.write(f"  Conductance: {data['conductance']:.2e} relative units\n\n")
                
                if len(state_names) == 2:
                    ratio = self.results[state_names[1]]['conductance'] / self.results[state_names[0]]['conductance']
                    f.write(f"CONDUCTANCE RATIO ({state_names[1]}/{state_names[0]}): {ratio:.3f}\n")
                    
                    if ratio < 1:
                        f.write(f"Drug binding DECREASES conductance by {(1-ratio)*100:.1f}%\n")
                    else:
                        f.write(f"Drug binding INCREASES conductance by {(ratio-1)*100:.1f}%\n")
            
            print("   Saved comparison summary to comparison_summary.txt")
    
    def create_comparison_plots(self):
        """Generate comprehensive comparison plots"""
        if len(self.results) < 2:
            print("⚠️  Need at least 2 states for comparison plots")
            return
        
        print(f"\n📊 Creating comparison plots...")
        
        state_names = list(self.results.keys())
        colors = ['blue', 'red', 'green', 'orange', 'purple'][:len(state_names)]
        
        # Main comparison figure
        fig = plt.figure(figsize=(20, 16))
        
        # Plot 1: Charge density comparison
        plt.subplot(3, 3, 1)
        for i, state in enumerate(state_names):
            data = self.results[state]
            plt.plot(data['positions']*1e9, data['charge_density']*1e-9, 
                    color=colors[i], linewidth=2.5, label=f'{state}', alpha=0.8)
        plt.title("Charge Density Distribution", fontsize=14, fontweight='bold')
        plt.xlabel("Position (nm)")
        plt.ylabel("Charge Density (C/nm³)")
        plt.grid(True, alpha=0.3)
        plt.legend()
        
        # Plot 2: Potential comparison
        plt.subplot(3, 3, 2)
        for i, state in enumerate(state_names):
            data = self.results[state]
            plt.plot(data['x_coords']*1e9, data['potential'], 
                    color=colors[i], linewidth=2.5, label=f'{state}', alpha=0.8)
        plt.title("Electrostatic Potential", fontsize=14, fontweight='bold')
        plt.xlabel("Position (nm)")
        plt.ylabel("Potential (V)")
        plt.grid(True, alpha=0.3)
        plt.legend()
        
        # Plot 3: Concentration comparison
        plt.subplot(3, 3, 3)
        for i, state in enumerate(state_names):
            data = self.results[state]
            plt.plot(data['x_coords']*1e9, data['concentration'], 
                    color=colors[i], linewidth=2.5, label=f'{state}', alpha=0.8)
        plt.title("Calcium Ion Concentration", fontsize=14, fontweight='bold')
        plt.xlabel("Position (nm)")
        plt.ylabel("Concentration (mM)")
        plt.grid(True, alpha=0.3)
        plt.legend()
        
        # Plot 4: Electric field comparison
        plt.subplot(3, 3, 4)
        for i, state in enumerate(state_names):
            data = self.results[state]
            plt.plot(data['x_coords']*1e9, data['electric_field']*1e-6, 
                    color=colors[i], linewidth=2.5, label=f'{state}', alpha=0.8)
        plt.title("Electric Field", fontsize=14, fontweight='bold')
        plt.xlabel("Position (nm)")
        plt.ylabel("Electric Field (MV/m)")
        plt.grid(True, alpha=0.3)
        plt.legend()
        
        # Plot 5: Total flux comparison
        plt.subplot(3, 3, 5)
        for i, state in enumerate(state_names):
            data = self.results[state]
            plt.plot(data['x_coords']*1e9, data['total_flux']*1e12, 
                    color=colors[i], linewidth=2.5, label=f'{state}', alpha=0.8)
        plt.title("Ion Flux", fontsize=14, fontweight='bold')
        plt.xlabel("Position (nm)")
        plt.ylabel("Total Flux (pmol/(cm²·s))")
        plt.grid(True, alpha=0.3)
        plt.legend()
        
        # Plot 6: Conductance bar chart
        plt.subplot(3, 3, 6)
        conductances = [self.results[state]['conductance'] for state in state_names]
        bars = plt.bar(state_names, conductances, color=colors[:len(state_names)], alpha=0.7, edgecolor='black')
        plt.title("Conductance Comparison", fontsize=14, fontweight='bold')
        plt.ylabel("Conductance (relative units)")
        plt.yscale('log')
        
        # Add value labels on bars
        for bar, value in zip(bars, conductances):
            height = bar.get_height()
            plt.text(bar.get_x() + bar.get_width()/2., height,
                    f'{value:.2e}', ha='center', va='bottom', fontweight='bold', rotation=45)
        
        # Plot 7: Flux components for first state
        plt.subplot(3, 3, 7)
        first_state = state_names[0]
        data = self.results[first_state]
        plt.plot(data['x_coords']*1e9, data['diffusion_flux']*1e12, 
                'orange', linewidth=2, label='Diffusion', alpha=0.8)
        plt.plot(data['x_coords']*1e9, data['migration_flux']*1e12, 
                'cyan', linewidth=2, label='Migration', alpha=0.8)
        plt.plot(data['x_coords']*1e9, data['total_flux']*1e12, 
                'k--', linewidth=2.5, label='Total')
        plt.title(f"Flux Components - {first_state}", fontsize=14, fontweight='bold')
        plt.xlabel("Position (nm)")
        plt.ylabel("Flux (pmol/(cm²·s))")
        plt.grid(True, alpha=0.3)
        plt.legend()
        
        # Plot 8: Flux components for second state
        if len(state_names) > 1:
            plt.subplot(3, 3, 8)
            second_state = state_names[1]
            data = self.results[second_state]
            plt.plot(data['x_coords']*1e9, data['diffusion_flux']*1e12, 
                    'orange', linewidth=2, label='Diffusion', alpha=0.8)
            plt.plot(data['x_coords']*1e9, data['migration_flux']*1e12, 
                    'cyan', linewidth=2, label='Migration', alpha=0.8)
            plt.plot(data['x_coords']*1e9, data['total_flux']*1e12, 
                    'k--', linewidth=2.5, label='Total')
            plt.title(f"Flux Components - {second_state}", fontsize=14, fontweight='bold')
            plt.xlabel("Position (nm)")
            plt.ylabel("Flux (pmol/(cm²·s))")
            plt.grid(True, alpha=0.3)
            plt.legend()
        
        # Plot 9: Difference plots
        if len(state_names) == 2:
            plt.subplot(3, 3, 9)
            state1, state2 = state_names[0], state_names[1]
            data1, data2 = self.results[state1], self.results[state2]
            
            # Interpolate to common grid for difference calculation
            x_common = data1['x_coords']  # Use first state's grid
            pot_diff = data2['potential'] - data1['potential']
            conc_diff = data2['concentration'] - data1['concentration']
            
            plt.plot(x_common*1e9, pot_diff*1000, 'b-', linewidth=2.5, label='ΔPotential (mV)')
            plt.plot(x_common*1e9, conc_diff, 'r-', linewidth=2.5, label='ΔConcentration (mM)')
            plt.title(f"Differences ({state2} - {state1})", fontsize=14, fontweight='bold')
            plt.xlabel("Position (nm)")
            plt.ylabel("Difference")
            plt.grid(True, alpha=0.3)
            plt.legend()
        
        plt.tight_layout()
        plt.savefig("channel_comparison_comprehensive.png", dpi=200, bbox_inches='tight')
        print("   Saved comprehensive comparison to channel_comparison_comprehensive.png")
        
        # Create a summary figure
        if len(state_names) == 2:
            fig, axes = plt.subplots(2, 2, figsize=(15, 12))
            
            # Conductance ratio
            ratio = self.results[state_names[1]]['conductance'] / self.results[state_names[0]]['conductance']
            axes[0,0].bar(['Conductance\nRatio'], [ratio], color='green' if ratio > 1 else 'red', alpha=0.7)
            axes[0,0].axhline(y=1, color='black', linestyle='--', alpha=0.5)
            axes[0,0].set_ylabel('Ratio (Bound/Unbound)')
            axes[0,0].set_title('Conductance Change', fontweight='bold')
            axes[0,0].text(0, ratio + 0.05*ratio, f'{ratio:.3f}', ha='center', va='bottom', fontweight='bold')
            
            # Potential overlays
            axes[0,1].plot(self.results[state_names[0]]['x_coords']*1e9, 
                          self.results[state_names[0]]['potential'], 
                          'b-', linewidth=3, label=state_names[0], alpha=0.8)
            axes[0,1].plot(self.results[state_names[1]]['x_coords']*1e9, 
                          self.results[state_names[1]]['potential'], 
                          'r-', linewidth=3, label=state_names[1], alpha=0.8)
            axes[0,1].set_xlabel('Position (nm)')
            axes[0,1].set_ylabel('Potential (V)')
            axes[0,1].set_title('Potential Comparison', fontweight='bold')
            axes[0,1].legend()
            axes[0,1].grid(True, alpha=0.3)
            
            # Concentration overlays
            axes[1,0].plot(self.results[state_names[0]]['x_coords']*1e9, 
                          self.results[state_names[0]]['concentration'], 
                          'b-', linewidth=3, label=state_names[0], alpha=0.8)
            axes[1,0].plot(self.results[state_names[1]]['x_coords']*1e9, 
                          self.results[state_names[1]]['concentration'], 
                          'r-', linewidth=3, label=state_names[1], alpha=0.8)
            axes[1,0].set_xlabel('Position (nm)')
            axes[1,0].set_ylabel('Concentration (mM)')
            axes[1,0].set_title('Concentration Comparison', fontweight='bold')
            axes[1,0].legend()
            axes[1,0].grid(True, alpha=0.3)
            
            # Flux comparison
            axes[1,1].plot(self.results[state_names[0]]['x_coords']*1e9, 
                          self.results[state_names[0]]['total_flux']*1e12, 
                          'b-', linewidth=3, label=state_names[0], alpha=0.8)
            axes[1,1].plot(self.results[state_names[1]]['x_coords']*1e9, 
                          self.results[state_names[1]]['total_flux']*1e12, 
                          'r-', linewidth=3, label=state_names[1], alpha=0.8)
            axes[1,1].set_xlabel('Position (nm)')
            axes[1,1].set_ylabel('Total Flux (pmol/(cm²·s))')
            axes[1,1].set_title('Flux Comparison', fontweight='bold')
            axes[1,1].legend()
            axes[1,1].grid(True, alpha=0.3)
            
            plt.tight_layout()
            plt.savefig("channel_summary_comparison.png", dpi=200, bbox_inches='tight')
            print("   Saved summary comparison to channel_summary_comparison.png")
        
        try:
            plt.show()
        except:
            print("   Display not available - all plots saved to files")

def main():
    """Main execution function"""
    print("🧬 CHANNEL CONDUCTANCE COMPARISON SIMULATOR")
    print("="*50)
    
    # Configuration - modify these paths as needed
    config = {
        'unbound': {
            'pdb_file': 'CAC.pdb',
            'charge_file': 'topol.top'
        },
        'bound': {
            'pdb_file': 'CAC_drug.pdb', 
            'charge_file': 'topol_drug.top'
        }
    }
    
    # Alternative configuration if you have different naming
    # Uncomment and modify as needed:
    """
    config = {
        'apo': {
            'pdb_file': 'channel_apo.pdb',
            'charge_file': 'charges_apo.top'
        },
        'holo': {
            'pdb_file': 'channel_holo.pdb',
            'charge_file': 'charges_holo.top'
        }
    }
    """
    
    simulator = ChannelPNPSimulator()
    
    # Process each state
    states_processed = []
    for state_name, files in config.items():
        pdb_file = files['pdb_file']
        charge_file = files['charge_file']
        
        # Check if files exist
        if not os.path.exists(pdb_file):
            print(f"⚠️  Warning: {pdb_file} not found, skipping {state_name} state")
            continue
        if not os.path.exists(charge_file):
            print(f"⚠️  Warning: {charge_file} not found, skipping {state_name} state")
            continue
        
        try:
            # Extract charge density
            positions, charge_density, x_min, x_max = simulator.extract_charge_density(
                pdb_file, charge_file, state_name)
            
            # Solve PNP equations
            simulator.solve_pnp(positions, charge_density, x_min, x_max, state_name)
            
            states_processed.append(state_name)
            
        except Exception as e:
            print(f"❌ Error processing {state_name} state: {e}")
            import traceback
            traceback.print_exc()
            continue
    
    if len(states_processed) == 0:
        print("❌ No states were successfully processed!")
        print("\nPlease ensure you have the required input files:")
        for state_name, files in config.items():
            print(f"  {state_name}: {files['pdb_file']} and {files['charge_file']}")
        return
    
    # Save results and create plots
    simulator.save_results()
    simulator.create_comparison_plots()
    
    # Print summary
    print(f"\n✅ SIMULATION COMPLETED SUCCESSFULLY!")
    print(f"   Processed {len(states_processed)} states: {', '.join(states_processed)}")
    
    if len(states_processed) >= 2:
        state_names = list(simulator.results.keys())
        ratio = simulator.results[state_names[1]]['conductance'] / simulator.results[state_names[0]]['conductance']
        print(f"\n🔍 KEY FINDINGS:")
        print(f"   Conductance ratio ({state_names[1]}/{state_names[0]}): {ratio:.3f}")
        
        if ratio < 1:
            print(f"   → Drug binding DECREASES conductance by {(1-ratio)*100:.1f}%")
        else:
            print(f"   → Drug binding INCREASES conductance by {(ratio-1)*100:.1f}%")
        
        # Additional insights
        charge1 = simulator.results[state_names[0]]['total_charge']
        charge2 = simulator.results[state_names[1]]['total_charge']
        print(f"   Total charge change: {charge1:.3f} → {charge2:.3f} e (Δ = {charge2-charge1:.3f} e)")
        
        max_E1 = simulator.results[state_names[0]]['max_E_field']
        max_E2 = simulator.results[state_names[1]]['max_E_field']
        print(f"   Max E-field change: {max_E1*1e-6:.2f} → {max_E2*1e-6:.2f} MV/m")
    
    print(f"\n📁 OUTPUT FILES GENERATED:")
    for state in states_processed:
        print(f"   - charge_density_{state.lower()}.txt")
        print(f"   - results_{state.lower()}.txt")
    if len(states_processed) >= 2:
        print(f"   - comparison_summary.txt")
        print(f"   - channel_comparison_comprehensive.png")
        print(f"   - channel_summary_comparison.png")

if __name__ == "__main__":
    # Check for command line arguments for custom file paths
    if len(sys.argv) > 1:
        print("Custom configuration mode...")
        # You can extend this to accept command line arguments
        # Example: python script.py unbound_pdb unbound_top bound_pdb bound_top
        pass
    
    main()