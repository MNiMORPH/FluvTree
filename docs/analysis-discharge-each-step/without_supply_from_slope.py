"""pytest plugin for the bite check: the processes have no set_supply_from_slope."""
from fluvtree.processes.alluvial import DiffusionProcess
from fluvtree.processes.evolving_channel import EvolvingChannel

del DiffusionProcess.set_supply_from_slope
del EvolvingChannel.set_supply_from_slope
