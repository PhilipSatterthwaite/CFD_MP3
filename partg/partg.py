import subprocess
import numpy as np
import matplotlib.pyplot as plt
import math


def read_field(filename):
    fields = {}
    current = None
    buffer = []

    with open(filename, "r") as f:
        for line in f:
            line = line.strip()

            # Detect new field
            if line.endswith(":"):
                if current is not None:
                    fields[current] = np.array(buffer, dtype=float)
                current = line[:-1]
                buffer = []
                continue

            # Skip empty lines
            if not line:
                continue

            # Read numeric data
            if current is not None:
                buffer.append([float(x) for x in line.split()])

    # Save last field
    if current is not None:
        fields[current] = np.array(buffer, dtype=float)

    return fields

def mach_testing():
    print("Running Part f: spatial convergence")
    t_end = -1
    delt = -1
    numx = 50
    for mach in machs:
        output_file = f'./partg/files/{mach:.0e}'.replace('e-', 'em').replace('e+', 'ep') + '.txt'
        print(output_file)
        process = subprocess.Popen(
            ["./mp2", str(numx), str(delt), str(t_end), str(mach), str(output_file)],
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True
        )

        for line in process.stdout:
            print(line, end='')

        process.wait()



def mach_testing_plot():

    n_mach = len(machs)

    # --- choose grid layout (roughly square) ---
    ncols = math.ceil(math.sqrt(n_mach))
    nrows = math.ceil(n_mach / ncols)

    # ---------- load all data first ----------
    all_data = []
    for mach in machs:
        output_file = (
            f'./partg/files/{mach:.0e}'
            .replace('e-', 'em')
            .replace('e+', 'ep')
            + '.txt'
        )

        data = read_field(output_file)
        dens = data["dens"]
        xvel = data["xvel"]
        yvel = data["yvel"]
        ener = data["ener"]
        velmag = np.sqrt(xvel**2 + yvel**2)
        
        all_data.append((mach, dens, xvel, yvel, ener, velmag))

    ny, nx = all_data[0][1].shape
    X, Y = np.meshgrid(np.arange(nx), np.arange(ny))

    # Define fields to plot
    fields_to_plot = [
        ('velmag', 5, '|v|', 'Velocity Magnitude'),
        ('xvel', 2, 'u', 'X Velocity'),
        ('yvel', 3, 'v', 'Y Velocity'),
        ('ener', 4, 'e', 'Energy'),
        ('dens', 1, r'$\rho$', 'Density')
    ]

    # ---------- plotting ----------
    for field_name, field_idx, label, title in fields_to_plot:
        fig, axes = plt.subplots(nrows, ncols, figsize=(5*ncols, 4*nrows))
        axes = np.atleast_2d(axes)

        for ax, data_tuple in zip(axes.flat, all_data):
            mach = data_tuple[0]
            field_data = data_tuple[field_idx]
            
            cf = ax.contourf(
                X, Y, field_data,
                levels=50
            )
            ax.set_title(f"Mach = {mach:.2f}")
            ax.set_xlabel("x")
            ax.set_ylabel("y")
            ax.invert_yaxis()
            
            # Add individual colorbar for this subplot
            plt.colorbar(cf, ax=ax, label=label)

        # Remove unused subplots
        for ax in axes.flat[len(all_data):]:
            ax.axis("off")

        fig.tight_layout()
        plt.savefig(f"{field_name}_mach_grid.png", dpi=300)
        plt.close()


machs = [0.05, 0.1, 0.2, 0.4, 0.8]
machs = [0.8]
mach_testing()
mach_testing_plot()