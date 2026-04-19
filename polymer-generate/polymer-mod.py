import random
r = 0
typeb = []
f2 = open('chain.dat' , 'w')
j = 0
for i in range(50):
	rand = random.uniform(0,1)
	if rand < 0.4: a = 'h'
	else : a = 'h'
	if i < 25 :
		r = i*1.0
		typeb.append(a)
		print('mon'+str(i+1)+'=new '+str(a)+'.move('+str(r)+',0,0)')
	else : 
		r =24.0- (i-25)*1.0
		typeb.append(a)
		print('mon'+str(i+1)+'=new '+str(a)+'.move('+str(r)+',1.0,0)')
for i in range(50-1):
	b = '$bond:backbone'+str(i+1)+ ' $atom:mon'+str(i+1)+'/'+str(typeb[i-1])+' $atom:mon'+str(i+2)+'/'+str(typeb[i])	
	print('%s'%(b),file = f2)
					

print(typeb)		


#typeb = ['p', 'p', 'p', 'h', 'p', 'h', 'p', 'p', 'h', 'p', 'h', 'p', 'p', 'p', 'p', 'p', 'p', 'h', 'h', 'h', 'p', 'h', 'p', 'p','h', 'p', 'h', #'h', 'p', 'h', 'h', 'p', 'p', 'p', 'p', 'h', 'h', 'p', 'h', 'p', 'p', 'h', 'p', 'h', 'h', 'p', 'h', 'p', 'p']
