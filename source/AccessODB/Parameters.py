'''
Define parameters in this script
'''
import numpy as np

class Parameters:


	def __init__(self):
		# SDV label for plastic strain
		# self.SDVLabel = ['SDV112', 'SDV113', 'SDV114', 'SDV115', 'SDV116', 'SDV117']
		# self.SDVLabel = ['SDV76', 'SDV77', 'SDV78', 'SDV79', 'SDV80', 'SDV81']
		self.SDVLabel = ['SDV7', 'SDV8', 'SDV9', 'SDV10', 'SDV11', 'SDV12']
		# Disp components
		self.ULabel = ['U1', 'U2', 'U3']
		# Read texture from file
		self.numGrain, self.Texture = self.getTexutre('./texture.txti')
		# Set up slip system
		self.Ctype = 'FCC'
		self.s, self.n = self.setUpRefSlipSystem(Ctype=self.Ctype)
		# Number of slip system
		self.numSlip = self.getNumSlip(Ctype=self.Ctype)
		# Material parameters in FIP: yield stress and kprime
		self.yieldStress = 210.0
		self.kprime = 1.0
		# \Delta CTD threshold
		self.deltaCTDTh = 0.0
		self.nCycle = 50 # After how many cycles of loading we grow the crack
		self.phi = 0.32 * self.nCycle 


	def getTexutre(self, textureFile):
		Texture = []
		with open(textureFile) as file:
			lines = file.readlines()
			totalLine = len(lines)
			for i, line in enumerate(lines):
				if i == 0:
					numGrain = int(line)
				if (i > 1) and (i < totalLine - 1) :
					Texture.append(np.fromstring(line, dtype=float, sep=','))
		return numGrain, np.array(Texture)


	# Number of slip system based on crystal type
	def getNumSlip(self, Ctype='HCP'):
		if Ctype == 'HCP':
			return 30
		elif Ctype == 'FCC':
			return 12
		else:
			return 'Currently only support HCP and FCC'


	# Inherit from Xiang's code
	def setUpRefSlipSystem(self, Ctype='HCP'):
		if Ctype == 'HCP':
			indexM   = [0.,  0.,  1.,   
	                    0.,  0.,  1.,   
	                    0.,  0.,  1.,   
					          
						0.5,   -0.866,  0.,   
	                    0.5,    0.866,  0.,   
	                    -1.,       0.,  0.,   

	                    0.439,  0.761,  0.478,   
	                    0.439, -0.761,  0.478,   
	                   -0.439,  0.761,  0.478,   
	                   -0.439, -0.761,  0.478,   
	                    0.8785,    0.,  0.478,   		   
	                   -0.8785,    0.,  0.478,   

	                    0.439,   0.761,    0.478,  
	                    0.439,   0.761,    0.478,  
	                    0.439,  -0.761,    0.478,  
	                    0.439,  -0.761,    0.478,  
	                   -0.439,   0.761,    0.478,  
	                   -0.439,   0.761,    0.478,  
	                   -0.439,  -0.761,    0.478,  
	                   -0.439,  -0.761,    0.478,  
	                   0.8785,      0.,    0.478,  
	                   0.8785,      0.,    0.478,  
	                  -0.8785,      0.,    0.478,  
	                  -0.8785,      0.,    0.478,  

	                    0.7331,  0.42325, 0.53239, 
	                   -0.7331,  0.42325, 0.53239, 
	                    0.7331, -0.42325, 0.53239, 
	                   -0.7331, -0.42325, 0.53239, 
	                        0.,   0.8465, 0.53239, 
	                        0.,  -0.8465, 0.53239]
	       
			indexS  =   [0.866,  0.5,  0.,  
	                    0.,     -1.,  0.,  
	                   -0.866,  0.5,  0.,  

						0.866,  0.5,  0.,   
					   -0.866,  0.5,  0.,   
	                    0.,  -1.,  0.,   

	                   -0.866,  0.5,  0.,  
	                    0.866,  0.5,  0.,  
	                   -0.866, -0.5,  0.,  
	                    0.866, -0.5,  0.,  
	                       0.,   1.,  0.,  
	                       0.,  -1.,  0.,  

	                   -0.461, -0.266,  0.8465,   
	                    0.,   -0.5324,  0.8465,   
	                    0.,    0.5324,  0.8465,   
	                   -0.461,  0.266,  0.8465,   
	                    0.461, -0.266,  0.8465,   
	                    0.,   -0.5324,  0.8465,   
	                    0.461,  0.266,  0.8465,   
	                    0.,    0.5324,  0.8465,   
	                   -0.461,  0.266,  0.8465,   
	                   -0.461, -0.266,  0.8465,   
	                    0.461, -0.266,  0.8465,   
	                    0.461,  0.266,  0.8465,   

	                 -0.46105, -0.2662,  0.8465,  
	                  0.46105, -0.2662,  0.8465,  
	                 -0.46105,  0.2662,  0.8465,  
	                  0.46105,  0.2662,  0.8465,  
	                       0., -0.5324,  0.8465,  
	                       0.,  0.5324,  0.8465]
		elif Ctype == 'FCC':
			indexM = [1.,  1., -1.,
					  1.,  1., -1.,
					  1.,  1., -1.,
					  1., -1., -1.,
					  1., -1., -1.,
					  1., -1., -1.,
					  1., -1.,  1.,
					  1., -1.,  1.,
					  1., -1.,  1.,
					  1.,  1.,  1., 
					  1.,  1.,  1.,
					  1.,  1.,  1. ]

			indexS = [0.,  1.,  1., 
					  1.,  0.,  1., 
					  1., -1.,  0., 
					  0.,  1., -1., 
					  1.,  0.,  1., 
					  1.,  1.,  0., 
					  0.,  1.,  1., 
					  1.,  0., -1., 
					  1.,  1.,  0., 
					  0.,  1., -1., 
					  1.,  0., -1., 
					  1., -1.,  0. ]
		else:
			return 'Currently only support HCP and FCC'

		dim = int(len(indexS)/3)
		indexS = np.transpose(np.reshape(np.array(indexS), (dim,3)))
		indexM = np.transpose(np.reshape(np.array(indexM), (dim,3)))
		
		# slip plane direction
		vecS = np.zeros((3, dim))
		# slip normal
		vecM = np.zeros((3, dim))
		for iSlip in range(dim):
			vecS[:, iSlip] = indexS[:, iSlip]/np.sqrt(np.dot(indexS[:, iSlip], indexS[:, iSlip]))
			vecM[:, iSlip] = indexM[:, iSlip]/np.sqrt(np.dot(indexM[:, iSlip], indexM[:, iSlip]))
		return vecS, vecM

# Test this script
if __name__ == '__main__':
	P = Parameters()