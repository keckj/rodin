# Distributed under the Boost Software License, Version 1.0.
"""Run the numerical extension using the same physical groups as the launch tests."""
import os
import sys
import Campaign
import Series

options = ['base', 'smooth', 'interface', 'focus', 'combined']
program = os.getenv('STEEL_TEST', 'PETSc_Next')


def reference(label,h,n):
    name, args = Series.driven(label,h,n)
    args[0] = program
    return 'N_'+name, args


def shot(i,label,f,t,tag='trial',plunge=False,width=3):
    _, args = Campaign.steel(i,f,t,width=width,reach=240)
    args[0] = program
    args += ['plunge' if plunge else 'layers',label]
    return f'N_W{i}-{tag}-{label}-{f}{t}', args


def angle(theta,label,h=.1875,dt=1.5,tag='scan',width=3):
    name = f'N_C-{tag}-{label}-{theta}'
    args = [program,57.7,theta,h,h/2,.75,240,width,dt,50000,0,0,'plunge',label]
    return name,args


def commands(batch):
    selected = sys.argv[2:] or options
    if batch=='benchmark':
        for h,n in [(.075,20),(.05,20),(.05,40)]:
            for label in selected:
                yield reference(label,h,n)
    elif batch=='trials':
        for f in (0,1):
            for i in (2,4):
                for label in selected:
                    yield shot(i,label,f,0)
    elif batch=='middle':
        for i in (2,4):
            for label in selected:
                name,args = shot(i,label,0,0,'middle')
                _,fine = shot(i,label,1,0)
                for j in (3,4):
                    args[j]=(args[j]+fine[j])/2
                yield name,args
    elif batch=='entry':
        for t in (1,0):
            for label in selected:
                yield shot(7,label,0,t,plunge=True)
    elif batch=='angle':
        for value in sys.argv[3:]:
            yield angle(float(value),sys.argv[2])
    elif batch=='depth':
        yield shot(7,'base',0,2,'wide',True,4.5)
        for t in (0,1,2):
            name,args = shot(7,'base',0,t,'iso',True)
            args[4] = args[3]
            yield name,args
        yield shot(7,'base',0,2,'deep',True)
    elif batch=='equal':
        for value in sys.argv[2:]:
            name,args = angle(float(value),'base',tag='iso')
            args[4] = args[3]
            yield name,args
    elif batch=='fallback':
        for label in ('carry','graded','guarded','preserve'):
            yield reference(label,.075,20)
            yield reference(label,.05,40)
            yield shot(7,label,0,1,'fallback',True)
            yield shot(7,label,0,0,'fallback',True)
        for h,n in [(.075,20),(.05,40),(.0375,40)]:
            name,args = reference('carry',h,n)
            args[4]=args[3]
            yield name.replace('carry','equalcarry'),args
        for t in (0,1,2):
            name,args = shot(7,'carry',0,t,'iso',True)
            args[4]=args[3]
            yield name,args
    elif batch=='resolve':
        for dt,tag,angles in [(1.5,'iso',[7.53125,7.6875,7.84375,8.15625,8.3125,8.46875,8.78125,8.9375]),
                              (.75,'short',[7.375,7.6875,8,8.15625,8.3125,8.46875,8.625,8.9375])]:
            for value in angles:
                name,args = angle(float(value),'base',dt=dt,tag=tag)
                args[4]=args[3]
                yield name,args
    elif batch=='startup':
        for h in (.05,.0375):
            for label in ('base','isotropic'):
                yield reference(label,h,80)
    elif batch=='deepcheck':
        for h,n in [(.075,20),(.05,40),(.0375,40),(.0375,80)]:
            name,args = reference('isotropic',h,n)
            args[12]='drivenDeep'
            yield name.replace('isotropic','floor'),args
    elif batch=='temporal':
        for h in (.05,.0375):
            name,args = reference('isotropic',h,160)
            args[12]='drivenDeep'
            yield name.replace('isotropic','floor'),args
            yield reference('isotropic',h,160)
    elif batch=='frozen':
        for i in range(1,8):
            name,args = shot(i,'base',0,1,'frozen',True)
            args[4]=args[3]
            yield name,args
    elif batch=='pitch':
        for value in (7.375,7.6875,8.,8.15625,8.3125,8.46875,8.625,8.78125,8.9375,9.25,9.09375):
            name,args = angle(value,'base',h=.25,tag='coarse')
            args[4]=args[3]
            yield name,args
    elif batch=='tall':
        for h,n in ((.075,20),(.05,40)):
            name,args = reference('arc',h,n)
            args[4],args[12]=args[3],'drivenTall'
            yield name.replace('arc','tallarc'),args
        for width in (3,4.5):
            for h in (.25,.1875):
                for t in (1,2):
                    name,args = shot(7,'arc',0,t,'tall'+str(width)+'h'+str(h),True,width)
                    args[3],args[4],args[12]=h,h,'tall'
                    yield name,args
            for value in (9.25,10.5,11.125,11.75,12.375,13.):
                name,args = angle(value,'arc',h=.25,tag='tall'+format(width,'g'),width=width)
                args[4],args[12]=args[3],'tall'
                yield name,args
    elif batch=='halve':
        width=float(sys.argv[2])
        for value in sys.argv[3:]:
            name,args = angle(float(value),'arc',h=.25,tag='tall'+format(width,'g'),width=width)
            args[4],args[12]=args[3],'tall'
            yield name,args
    elif batch=='wider':
        name,args=Series.driven('arc',.075,20,width=4.5)
        args[0],args[4]=program,args[3]
        yield 'N_'+name,args
        for t in (1,2):
            name,args = shot(7,'arc',0,t,'widearc',True,4.5)
            args[3],args[4],args[12]=.25,.25,'through'
            yield name,args
        for value in (9.25,10.5,11.125,11.75,12.375,13.):
            name,args=angle(value,'arc',h=.25,tag='widearc',width=4.5)
            args[4],args[12]=args[3],'through'
            yield name,args
        for value in (8.625,8.9375):
            name,args=angle(value,'base',dt=.75,tag='pastshort')
            args[4],args[12]=args[3],'through'
            yield name,args
    elif batch=='beyond':
        h=float(sys.argv[2])
        for value in sys.argv[3:]:
            name,args = angle(float(value),'arc',h=h,tag='arc'+str(h))
            args[4],args[12]=args[3],'through'
            yield name,args
    elif batch=='arc':
        for label in ('arc','arcCarry'):
            for h,n in ((.075,20),(.05,40)):
                yield reference(label,h,n)
                name,args = reference(label,h,n)
                args[4],args[12]=args[3],'drivenDeep'
                yield name.replace(label,'floor'+label),args
            for t in (1,2):
                for h,tag in ((.1875,'meridian'),(.25,'arcwide')):
                    name,args = shot(7,label,0,t,tag,True)
                    args[3],args[4],args[12]=h,h,'through'
                    yield name,args
            for i in (2,4):
                yield shot(i,label,0,0,'meridian')
    elif batch=='refine':
        for i in (2,4):
            for f,t in ((1,1),(0,2)):
                name,args = shot(i,'base',f,t,'refine',True)
                args[4]=args[3]
                yield name,args
        for value in (7.375,7.53125,7.6875,7.84375,8.,8.15625,8.3125,8.46875,8.625):
            name,args = angle(value,'base',h=.15,tag='fine')
            args[4]=args[3]
            yield name,args
    elif batch=='clearance':
        for h,tag in ((.1875,'deep'),(.25,'larger')):
            for width in (3,4.5):
                for label in ('base','carry'):
                    name,args = shot(7,label,0,2,tag+str(width),True,width)
                    args[3],args[4],args[5],args[12]=h,h,2.25,'through'
                    yield name,args
    elif batch=='return':
        for label in ('base','carry'):
            for t in (1,2):
                name,args = shot(7,label,0,t,'coarse',True)
                args[3],args[4],args[12]=.25,.25,'through'
                yield name,args
        for value in (9.40625,9.5625,9.71875,9.875,10.03125,10.1875,10.5,11.125,12.375):
            name,args = angle(value,'base',h=.25,tag='long')
            args[4],args[12]=args[3],'through'
            yield name,args
    elif batch=='descent':
        for label in ('carry','base'):
            for tag in ('continued','layered'):
                for t in (1,2,3):
                    if label=='base' and t==1:
                        continue
                    name,args = shot(7,label,0,t,tag,True)
                    if tag=='continued':
                        args[4]=args[3]
                    args[12]='through'
                    yield name,args
    elif batch=='through':
        name,args = shot(7,'base',0,1,'through',True)
        args[4],args[12]=args[3],'through'
        yield name,args
        for tag,h,dt,angles in [('past',.1875,1.5,(8.625,8.78125,8.9375,9.25)),
                                ('pastshort',.1875,.75,(8.46875,)),
                                ('pastcoarse',.25,1.5,(9.09375,9.25))]:
            for value in angles:
                name,args = angle(value,'base',h=h,dt=dt,tag=tag)
                args[4],args[12]=args[3],'through'
                yield name,args
    else:
        raise ValueError(batch)


if __name__ == '__main__':
    Campaign.commands = commands
    Campaign.main()
