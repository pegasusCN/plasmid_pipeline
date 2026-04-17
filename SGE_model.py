# !/usr/bin/env python
# -*- coding: utf-8 -*-

import os
import sys
import pandas as pd
import numpy as np
import semopy
from semopy import Model

rawPath = './'

inputDf = pd.read_csv(rawPath + '结构方程模型数据_norm.csv',sep=',',header=0,index_col=0).transpose()

model = Model('''
#	#模型结构关系
	bacteria ~ ion
        # bacteria ~ virus
        bacteria ~ metabolome
        # bacteria ~ bacteriaPathway
        bacteria ~ plasmid
        ion ~ bacteria
        # ion ~ virus
        ion ~ metabolome
        # ion ~ bacteriaPathway
        ion ~ plasmid
        # virus ~ bacteria
        # virus ~ ion
        # virus ~ metabolome
        # virus ~ bacteriaPathway
        # virus ~ plasmid
        metabolome ~ bacteria
        metabolome ~ ion
        # metabolome ~ virus
        # metabolome ~ bacteriaPathway
        metabolome ~ plasmid
        # bacteriaPathway ~ bacteria
        # bacteriaPathway ~ ion
        # bacteriaPathway ~ virus
        # bacteriaPathway ~ metabolome
        plasmid ~ bacteria
        plasmid ~ ion
        # plasmid ~ virus
        plasmid ~ metabolome
	#模型参数定义
        bacteria =~ Enterobacterales
        ion =~ Ni+Ti
        # virus =~ Punavirus+Muvirus
        metabolome =~ HMDB0059750+HMDB0001855
        # bacteriaPathway =~ Nicotine_addiction+Synaptic_vesicle_cycle
        plasmid =~ NZ_CP038858.1+NZ_CP010135.1+NZ_CP048383.1
	#模型的协方差矩阵
        bacteria ~~ ion
        # bacteria ~~ virus
        bacteria ~~ metabolome
        # bacteria ~~ bacteriaPathway
        bacteria ~~ plasmid
        # ion ~~ virus
        ion ~~ metabolome
        # ion ~~ bacteriaPathway
        ion ~~ plasmid
        # virus ~~ metabolome
        # virus ~~ bacteriaPathway
        # virus ~~ plasmid
        # metabolome ~~ bacteriaPathway
        metabolome ~~ plasmid
''')

res_opt = model.fit(inputDf)
estimates = model.inspect()
stats = semopy.calc_stats(model)
print (stats.T)
print (estimates)
stats.T.to_csv(rawPath + 'MultiData-CRC-0-1-Enterobacterales_modeling-stats.csv',sep=',',header=True,index=True)
estimates.to_csv(rawPath + 'MultiData-CRC-0-1-Enterobacterales_modeling-estimates.csv',sep=',',header=True,index=True)
gg = semopy.semplot(model,'./test.png', plot_covs=True)

