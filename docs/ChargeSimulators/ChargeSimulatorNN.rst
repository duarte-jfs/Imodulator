ChargeSimulatorNN
=================

.. _NextNano: https://www.nextnano.com/error_pages/404.php

.. _nextnanopy: https://github.com/nextnanopy

In semiconductor-based electro-optic modulators, the way charge carriers get redistributed along the device's cross section with applied voltage plays a crucial role influencing not only the electro-optic response, but also the RF properties of the device. For this reason, we must account for position and voltage dependent :math:`\epsilon_{rf}(x,y,V)` as well as :math:`\Delta \epsilon_{opt}(x,y,V)` in the simulation of the device's RF and electro-optical response.

The `ChargeSimulatorNN` is a 1D poisson-drift-diffusion simulator based on the commercial software NextNano_ and their open-source python interface nextnanopy_. It was created to provide a fast and effective way to include charge transport data into electro-optical simulations. The vast majority of III-V electro-optical modulators follow a vertical design like in the picture below, where the approximation that the 1D profile is copied in the horizontal direction is a very good one. For this reason, we have limited the use of this simulator to such cases.

.. note::
   The generalization of the package to horizontal diodes such as the common silicon PN junctions ought to be simple to implement. However, due to time constraints, we are keeping it like this for the moment. If you need to implement such a feature, feel free to reach out and we will help you implement it.

.. figure:: imgs/charge_transport_1D_interpolation.png
   :width: 80%
   :align: center

   Illustration of the 1D to 2D data interpolation performed with the `ChargeSimulatorNN`.

Layer inputs
------------

``ChargeSimulatorNN`` writes one ``region`` of the nextnano ``structure`` section for every polygon that the simulation line crosses, except the polygons named ``substrate`` and ``background``. Each of these must be a :class:`SemiconductorPolygon <imodulator.PhotonicPolygon.SemiconductorPolygon>` with the following keys in its ``charge_transport_simulator_kwargs``:

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - Key
     - Meaning
   * - ``material_definition``
     - nextnano material name. ``None`` gives ``"Ga(x)In(1-x)As(y)P(1-y)"``.
   * - ``alloy_type``
     - ``"quaternary_constant"`` for a constant composition, or ``"quaternary_linear"`` for a composition that changes linearly across the polygon (see `Graded (linear) alloys`_). If the key is missing or ``None``, ``"quaternary_constant"`` is used.
   * - ``alloy_x``
     - The :math:`x` of ``material_definition``, i.e. the Ga fraction of InGaAsP. A number, or ``[x_start, x_end]`` for ``"quaternary_linear"``.
   * - ``alloy_y``
     - The :math:`y` of ``material_definition``, i.e. the As fraction of InGaAsP. A number, or ``[y_start, y_end]`` for ``"quaternary_linear"``.
   * - ``doping_type``
     - ``"n"`` (donors) or ``"p"`` (acceptors).
   * - ``doping_conc``
     - Doping concentration in :math:`\mathrm{cm^{-3}}`, constant over the polygon.

Both ``alloy_x`` and ``alloy_y`` are always written to the input file, so every layer is described as a quaternary. Binaries and ternaries are special cases of it: InP is ``alloy_x=0, alloy_y=0``, and InGaAs lattice matched to InP is ``alloy_y=1`` with ``alloy_x`` close to 0.47. The fractions are written to the input file with two decimals.

Graded (linear) alloys
----------------------

For a layer whose composition changes linearly across its thickness, for example a graded interface between a quaternary waveguide core and the InP cladding, set ``alloy_type`` to ``"quaternary_linear"`` and give ``alloy_x`` and ``alloy_y`` as ``[start, end]`` pairs. The layer below goes from Q(1.25) (:math:`y = 0.53`) at its bottom to InP at its top:

.. code-block:: python

    wg2 = imodulator.SemiconductorPolygon(
        shapely.box(-0.5, 0.9, 0.5, 1.2),
        name="wg2",
        # ... optical, RF and EO inputs as for any other polygon
        charge_transport_simulator_kwargs={
            "material_definition": "Ga(x)In(1-x)As(y)P(1-y)",
            "alloy_type": "quaternary_linear",
            "alloy_x": [0.243, 0.0],  # Ga fraction at the start and at the end
            "alloy_y": [0.53, 0.0],  # As fraction at the start and at the end
            "doping_type": "n",
            "doping_conc": 1e16,
        },
    )

``ChargeSimulatorNN`` writes this as a ``quaternary_linear`` region. Its ``x`` entry gives the positions in nm where the start and the end values apply. The 1D coordinate of nextnano is the device :math:`y` coordinate, so with a vertical simulation line ``wg2`` spans 900 nm to 1200 nm:

.. code-block:: text

    region{
        line{x = [900.00,1200.00]}
        quaternary_linear{
            name = "Ga(x)In(1-x)As(y)P(1-y)"
            alloy_x = [0.24, 0.00]
            alloy_y = [0.53, 0.00]
            x = [900.00,1200.00]
        }
        doping{
            constant{
                name= "n-type"
                conc= 1.00e+16
            }
        }
    }

The start and end positions come from the simulation line, not from the polygon:

- The start values apply where the simulation line enters the polygon, and the end values where it leaves it. With the simulation line drawn from the bottom to the top of the device, as in the tutorials, the start values belong to the bottom of the layer.
- If the simulation line starts or ends inside the polygon, the grading starts or ends at that point instead of at the polygon edge.

Things to keep in mind:

- ``quaternary_linear`` needs nextnano++ 2026-02-05 or newer.
- nextnano changes :math:`x` and :math:`y` linearly and independently of each other. For InGaAsP the lattice-matched :math:`x(y)` is slightly curved, so the middle of a graded layer is slightly off lattice match. For a grading from Q(1.25) to InP the difference is at most about 0.001 in the Ga fraction, which is smaller than the rounding to two decimals.
- Only the charge-transport solve sees the grading. ``optical_material``, ``rf_eps`` and the electro-optic model (``electro_optic_module_kwargs``) take a single composition per polygon. ``ChargeSimulatorSolcore`` ignores ``alloy_type`` and reads the material from ``sol_obp_material``, and ``ChargeSimulatorCHARGE`` uses only the first value of ``alloy_y``.
- To let the optical and electro-optic models follow the grading, split the layer into several polygons. Grade each one over its own part of the layer and give it its own mean composition for the optical index and the electro-optic model. The same approach builds profiles that are not linear: give each polygon its own start and end values to get a piecewise-linear profile.
- The input file asks nextnano to write the composition it used (``output_alloy_composition{}``). Check it in ``Structure/alloy_composition.dat`` in the output folder of the run.

The tutorial :doc:`Graded alloys with ChargeSimulatorNN <../Tutorials/graded_alloy_nextnano/graded_alloy_nextnano>` goes through a complete example. It compares an abrupt and a graded core/cladding interface, checks the composition profile, and splits the graded layer into several polygons.

.. autoclass:: imodulator.ChargeSimulator.ChargeSimulatorNN
   :members:
   :special-members: __init__


References
----------

.. bibliography::
   :filter: docname in docnames
   :style: plain
