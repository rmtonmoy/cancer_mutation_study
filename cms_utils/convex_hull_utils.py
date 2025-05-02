from scipy.spatial import ConvexHull, convex_hull_plot_2d
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors


plt.rcParams['lines.markersize'] = 1  # Change to your preferred default size
plt.rcParams['font.family'] = 'DejaVu Sans'


def save_convex_hull(hull, pnts, path):
    plt.clf()  # Clears the current figure

    norm = mcolors.LogNorm()
    # Plot hexbin of points (if you have many points)
    hb = plt.hexbin(pnts[:, 0], pnts[:, 1], gridsize=120, cmap='magma', alpha=0.7, mincnt=1, norm=norm)
    
    cbar = plt.colorbar(hb)
    # Set actual counts as ticks
    counts = hb.get_array()  # Get the raw counts from hexbin
    counts = counts[counts > 0]  # Remove zero counts to avoid log errors
    tick_vals = np.geomspace(counts.min(), counts.max(), num=5)  # Log-spaced values
    tick_vals = np.round(tick_vals).astype(int)  # Convert to nearest integers

    cbar.set_ticks(tick_vals)  # Set tick locations
    cbar.set_ticklabels([str(t) for t in tick_vals])  # Convert to string for display

    cbar.set_label('Counts')


    for simplex in hull.simplices:
        plt.plot(pnts[simplex, 0], pnts[simplex, 1], 'r-', linewidth=1)  # Red outline



    # Plot the convex hull
    #plt.plot(hull.points[hull.vertices, 0], hull.points[hull.vertices, 1], 'r-', lw=1, label="Convex Hull")
    #plt.fill(hull.points[hull.vertices, 0], hull.points[hull.vertices, 1], 'r', alpha=0.2)
    
    # Plot the line y = x
    x_line = np.linspace(0, 1, 100)
    y_line = x_line  # Since y = x
    plt.plot(x_line, y_line, label='y = x', color='red', linestyle='--')
    
    # Enforce equal axes (unit square)
    plt.gca().set_aspect('equal', adjustable='box')
    # Set the limits to make it a unit square
    plt.xlim(-0.2, 1)
    plt.ylim(-0.2, 1)

    plt.legend()
    #plt.show()
    plt.savefig(path)
    return plt.gcf()


def get_convex_hull(pnts):
    np_pnts = np.array(pnts)
    hull = ConvexHull(np_pnts)
    return hull


def save_convex_hull_from_points(pnts, path):
    h = get_convex_hull(pnts)
    return save_convex_hull(h, np.array(pnts), path)


if __name__ == "__main__":
    pnts = [[0.0, 0.0], [.6, 0.0], [.4, .8], [0.0, .6], [0.5, 0.5], [0.2, 0.2]]
    save_convex_hull_from_points(pnts, "output.png")
