"""Partition test. Standard library only. Internal arguments are documented separately."""
residues = (2, 6, 8, 10, 14, 18, 20, 22, 26, 28, 32, 34, 40, 42, 46, 50, 52, 54, 58, 60, 66, 68, 70, 74, 80, 82, 90, 98, 100, 102, 104, 106, 110, 114, 116, 118, 122, 124, 128, 130, 136, 138, 142, 146, 148, 150, 154, 156, 162, 164, 170, 178, 186)
bmq = tuple(n for n in range(140,301,2) if n%192 in residues)
p2 = (144, 158, 160, 168, 192, 256, 264, 276, 288)
p3 = (166, 174, 180, 184, 196, 230, 236, 254, 270, 278, 300)
p5 = (152, 172, 182, 190, 222, 228, 248, 268, 286)
main = (204, 216, 284)
more3 = (140, 188, 208)
mahowald = (176, 280)
tmf = (240,)
targets = tuple(range(140,301,2))

def partition(parts):
    return sorted(n for row in parts for n in row) == list(targets)

parts=(bmq,p2,p3,p5,main,more3,mahowald,tmf)
if not partition(parts) or partition(parts[:-1]) or partition(parts+(p2,)):
    raise ArithmeticError("partition test")
if bmq != (142, 146, 148, 150, 154, 156, 162, 164, 170, 178, 186, 194, 198, 200, 202, 206, 210, 212, 214, 218, 220, 224, 226, 232, 234, 238, 242, 244, 246, 250, 252, 258, 260, 262, 266, 272, 274, 282, 290, 292, 294, 296, 298):
    raise ArithmeticError("Corollary 1.5")
# At 5 write beta_{i/j} as (i,j) and beta_i as (i,1).
beta = lambda i,j=1 : 48*i-8*j-2
a,b,c,d = (beta(i) for i in (1,2,3,4))
if p5 != (4*a,a+c,d,5*a,beta(5,2),6*a,3*a+c,b+d,4*a+c):
    raise ArithmeticError("at prime 5")
def mah_range(j,k):
    return j in (7,8) and 2 <= k < 2**(j-4)

parameters = ((7,6),(8,3))
if (not all(mah_range(j,k) for j,k in parameters) or mah_range(8,1)
        or mahowald != tuple(2**j+8*k for j,k in parameters)):
    raise ArithmeticError("Mahowald range")
print('BMQ, p2, p3, p5, main, more3, Mahowald, tmf', tuple(map(len, parts)))
print('sum',sum(map(len,parts)))
