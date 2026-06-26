The inner loop is a autonomous discovery of protein function that will be implemented in the KBase Datalake.

The KBase datalake is a community platform designed towards new AI discovery era.

Previous concepts were conceived for "KSEED"

The loop consists evaluate existing data and estimate new hypothesis based on several evidence factors.

Currently design to "suggest" functional annotation. But ideally should suggest actual reactions.

Current:
P(F | g, E)

Next iteration (harder):

P(R | E) -> likelilhood of a reaction given evidence. Evidence = Taxa, Annotation, Genome-Scale Model, Neighborhood, Co-occurrence, (evironment?)

Motivation:
Reactions that a "protein" are way more "fluid" vs a function. i.e., 2 genomes may have a protein with identical function but they can perform different reactions (technically same reaction core but accept different substrates, promiscuity based on small protein modifications, enviroment condictions,etc)

project.tex contains design plans to close the loop.