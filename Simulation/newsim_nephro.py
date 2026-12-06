
from cc3d import CompuCellSetup
        

from newsim_nephroSteppables import newsim_nephroSteppable

CompuCellSetup.register_steppable(steppable=newsim_nephroSteppable(frequency=1))



        
from newsim_nephroSteppables import chemoGradientSteppable
CompuCellSetup.register_steppable(steppable=chemoGradientSteppable(frequency=1))


        
from newsim_nephroSteppables import mitosisSteppable
CompuCellSetup.register_steppable(steppable=mitosisSteppable(frequency=1))

CompuCellSetup.run()
