import numpy as np

# Convert stress tensor to von Mises stress
def convertVonmises(stress):
    vonmises = np.sqrt(0.5*(stress[0]**2 + stress[1]**2 + stress[2]**2 - stress[0]*stress[1] - stress[1]*stress[2] - stress[2]*stress[0] + 3*(stress[3]**2 + stress[4]**2 + stress[5]**2)))
    return vonmises

if __name__ == '__main__':
    stress1 = [9.89980858e+08, 8.79734765e+08, 1.39250599e+09, 1.84949091e+08, 1.25579056e+08, 6.56188992e+06]
    stress2 = [1.34196465e+09, 1.16081307e+09, 2.02324817e+09, 3.19760322e+08, 1.97402184e+08, 1.45075270e+08]
    stress3 = [9.56930053e+08, 7.52890787e+08, 1.68088774e+09, 2.81013317e+08, 1.20576829e+08, 1.24596313e+08]
    vonmises1= convertVonmises(stress1)
    vonmises2= convertVonmises(stress2)
    vonmises3= convertVonmises(stress3)
    vonmises = [vonmises1, vonmises2, vonmises3]
    print('vonmises = ', vonmises)