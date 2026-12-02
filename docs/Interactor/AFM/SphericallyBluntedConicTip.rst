SphericallyBluntedConicTip
--------------------------

The SphericallyBluntedConicTip potential models an AFM tip as a cone that ends in a sphere. This geometry is often used to represent real AFM tips more accurately than simple spherical models.

The sphere is centered at the tip particle and its radius is the radius of that particle. The cone opens towards +z, is tangent to the sphere and has no upper end.

The tip-sample interaction is the one of SphericalTip, evaluated at the distance :math:`d` to the surface of the tip. With :math:`(\rho,z)` the cylindrical coordinates of the particle relative to the tip and :math:`\theta` the half-angle of the cone:

.. math::

   d = \begin{cases}
   \sqrt{\rho^2+z^2} - R_{\text{tip}} & z\cos\theta + \rho\sin\theta \le 0 \\
   \rho\cos\theta - z\sin\theta - R_{\text{tip}} & \text{otherwise}
   \end{cases}

The tip-chip interaction and the motion of the chip are also those of SphericalTip.

----

* **type**: ``AFM``, ``SphericallyBluntedConicTip``
* **parameters**: those of SphericalTip and

  * ``tipAngle``: ``real``: Half-angle of the conical part of the tip, in radians, in the range :math:`[0,\pi/2)`

Example:

.. code-block::

   "afmTip":{
     "type":["AFM","SphericallyBluntedConicTip"],
     "labels":["idSet_i","idSet_j",
               "epsilon","sigma","K","Kxy","tipAngle",
               "tipVelocity","startChipPosition","indentationStartStep"],
     "data":[[[0],[1,2,3],
              1.0,1.0,1.0,10.0,0.261799,
              -0.5,[0.0,0.0,50.0],1000]]
   }

.. warning::
   The cone has no upper end, so the box has to be large enough in z for a particle below the tip not to be seen, through the periodic boundary, as a particle above it.
