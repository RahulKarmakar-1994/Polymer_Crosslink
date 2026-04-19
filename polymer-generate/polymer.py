import random
r = 0
typeb = []
f2 = open('chain.dat' , 'w')
j = 0
for i in range(25,50):
	r =76.8- (i-25)*3.1
	rand = random.randint(0,1)
	#print(rand)
	if rand == 0:
		a = 'p'
		typeb.append(a)
		print('mon'+str(i+1)+'=new p.move('+str(r)+',3.2,0)')
	else:
		a = 'h'
		typeb.append(a)
		print('mon'+str(i+1)+'=new h.move('+str(r)+',3.2,0)')
	
for i in range(1,25):
	if i!=24:
		b = '$bond:backbone'+str(i+25)+ ' $atom:mon'+str(i+25)+'/'+str(typeb[i-1])+' $atom:mon'+str(i+25+1)+'/'+str(typeb[i])	
		print('%s'%(b),file = f2)
					

print(typeb)		


#typeb = ['p', 'p', 'p', 'h', 'p', 'h', 'p', 'p', 'h', 'p', 'h', 'p', 'p', 'p', 'p', 'p', 'p', 'h', 'h', 'h', 'p', 'h', 'p', 'p','h', 'p', 'h', #'h', 'p', 'h', 'h', 'p', 'p', 'p', 'p', 'h', 'h', 'p', 'h', 'p', 'p', 'h', 'p', 'h', 'h', 'p', 'h', 'p', 'p']
