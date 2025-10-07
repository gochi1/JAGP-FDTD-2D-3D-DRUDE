#https://stackoverflow.com/questions/10490302/how-do-you-create-a-legend-for-a-contour-plot

# Create a simple contour plot with labels using default colors.
import matplotlib
import numpy as np
import matplotlib.cm as cm
import matplotlib.mlab as mlab
import matplotlib.pyplot as plt
import scipy

#https://stackoverflow.com/questions/64780530/attributeerror-module-matplotlib-mlab-has-no-attribute-bivariate-normal
def bivariate_normal(X, Y, sigmax=1.0, sigmay=1.0,
                 mux=0.0, muy=0.0, sigmaxy=0.0):
    """
    Bivariate Gaussian distribution for equal shape *X*, *Y*.
    See `bivariate normal
    <http://mathworld.wolfram.com/BivariateNormalDistribution.html>`_
    at mathworld.
    """
    Xmu = X-mux
    Ymu = Y-muy

    rho = sigmaxy/(sigmax*sigmay)
    z = Xmu**2/sigmax**2 + Ymu**2/sigmay**2 - 2*rho*Xmu*Ymu/(sigmax*sigmay)
    denom = 2*np.pi*sigmax*sigmay*np.sqrt(1-rho**2)
    return np.exp(-z/(2*(1-rho**2))) / denom

matplotlib.rcParams['xtick.direction'] = 'out'
matplotlib.rcParams['ytick.direction'] = 'out'

delta = 0.025
x = np.arange(-3.0, 3.0, delta)
y = np.arange(-2.0, 2.0, delta)
X, Y = np.meshgrid(x, y)
#Z1 = mlab.bivariate_normal(X, Y, 1.0, 1.0, 0.0, 0.0)
'''
https://stackoverflow.com/questions/63623170/an-equivalent-function-to-matplotlib-mlab-bivariate-normal
the call:

Z = matplotlib.mlab.bivariate_normal(X, Y, sig_x, sig_y, mu_x, mu_y, sig_xy)
becomes:

rv = scipy.stats.multivariate_normal([mu_x, mu_y], [[sig_x, sig_xy], [sig_xy, sig_y]])
Z = rv.pdf(np.dstack((X, Y)))
'''
if 0:    
    mu_x, mu_y = 0.0, 0.0
    sig_x, sig_y, sig_xy = 1.0, 1.0, 1.0
    rv = scipy.stats.multivariate_normal([mu_x, mu_y], [[sig_x, sig_xy], [sig_xy, sig_y]])
    Z1 = rv.pdf(np.dstack((X, Y)))

#Z2 = mlab.bivariate_normal(X, Y, 1.5, 0.5, 1, 1)
    mu_x, mu_y = 1.0, 1.0
    sig_x, sig_y, sig_xy = 1.5, 1.5, 1.5
    rv = scipy.stats.multivariate_normal([mu_x, mu_y], [[sig_x, sig_xy], [sig_xy, sig_y]])
    Z2 = rv.pdf(np.dstack((X, Y)))
else:    
    Z1 = bivariate_normal(X, Y, 1.0, 1.0, 0.0, 0.0)
    Z2 = bivariate_normal(X, Y, 1.5, 0.5, 1, 1)
# # difference of Gaussians
Z = 10.0 * (Z2 - Z1)



# Create a simple contour plot with labels using default colors.  The
# inline argument to clabel will control whether the labels are draw
# over the line segments of the contour, removing the lines beneath
# the label
plt.figure()
CS = plt.contour(X, Y, Z)
plt.clabel(CS, inline=1-1, fontsize=10)
plt.title('Simplest default with labels')

labels = ['line1', 'line2','line3','line4','line5', 'line6']
#for i in range(len(labels)):
for i in range(1,6):
    CS.collections[i].set_label(labels[i])

#CS.collections[0].set_label("labels[i]")    

plt.legend(loc='upper left')
#plt.legend()

plt.show()