#
# Retrieve XY data from matplotlib figure [duplicate]
import matplotlib.pyplot as plt

lines = plt.plot([1,2,3],[4,5,6],[7,8],[9,10])
plt.show()

for i,res in enumerate(lines):
    print(f'{i=}, {lines[i].get_data()=}')


# res1 = lines[0].get_data()
# #Out[3]: (array([1, 2, 3]), array([4, 5, 6]))
# res2 = lines[1].get_data()
# #Out[4]: (array([7, 8]), array([ 9, 10]))

# res = plt.gca().get_lines().get_xydata()
# #print(f'{lines. .get_lines()=}')


'''
In [1]: import matplotlib.pyplot as plt

In [2]: plt.plot([1,2,3],[4,5,6])
Out[2]: [<matplotlib.lines.Line2D at 0x30b2b10>]

In [3]: ax = plt.gca() # get axis handle

In [4]: line = ax.lines[0] # get the first line, there might be more

In [5]: line.get_xdata()
Out[5]: array([1, 2, 3])

In [6]: line.get_ydata()
Out[6]: array([4, 5, 6])

In [7]: line.get_xydata()
Out[7]: 
array([[ 1.,  4.],
       [ 2.,  5.],
       [ 3.,  6.]])
'''

# https://stackoverflow.com/questions/23345165/python-how-to-get-the-data-from-an-plt-imshow
import matplotlib.pyplot as plt 
import numpy as np 
from matplotlib.colors import LogNorm 
      
dx, dy = 0.015, 0.05
y, x = np.mgrid[slice(-4, 4 + dy, dy), 
                slice(-4, 4 + dx, dx)] 
z = (1 - x / 3. + x ** 5 + y ** 5) * np.exp(-x ** 2 - y ** 2) 
z = z[:-1, :-1] 
z_min, z_max = -np.abs(z).max(), np.abs(z).max() 
  
c = plt.imshow(z, cmap ='Greens', vmin = z_min, vmax = z_max, 
                 extent =[x.min(), x.max(), y.min(), y.max()], 
                    interpolation ='nearest', origin ='lower') 



plt.colorbar(c) 
  
plt.title('matplotlib.pyplot.imshow() function Example',  
                                     fontweight ="bold") 
plt.show() 

res = c.get_array() 
print(f'{res=}')

c.set_array(res) 
plt.imshow(res)
plt.show() 
tmp=1