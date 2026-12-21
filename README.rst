iAnnotateSV: Annotation of structural variants detected from NGS
================================================================

:Author: `Ronak H Shah <http://github.com/rhshah>`_
:Contributors: `Gowtham Jayakumaran <https://github.com/andurill>`_ and `Ian Johonson <https://github.com/ionox0>`_
:Contact: rons.shah@gmail.com
:Source code: http://github.com/rhshah/iAnnotateSV
:License: `Apache License 2.0 <http://www.apache.org/licenses/LICENSE-2.0>`_

.. image:: https://img.shields.io/pypi/v/iAnnotateSV.svg
        :target: https://pypi.python.org/pypi/iAnnotateSV

.. image:: https://zenodo.org/badge/18929/rhshah/iAnnotateSV.svg
   :target: https://zenodo.org/badge/latestdoi/18929/rhshah/iAnnotateSV

iAnnotateSV is a Python library and command-line software toolkit to annotate and
visualize structural variants detected from Next Generation DNA sequencing data. This works for majority is just re-writing of a tool called dRanger_annotate written in matlab by Mike Lawrence at Broad Institue. 
But it also has some additional functionality and control over the annotation w.r.t the what transcripts to be used for annotation.
It is designed for use with hybrid capture, including both whole-exome and custom target panels, and
short-read sequencing platforms such as Illumina.

Citation
========

We are in the process of publishing a manuscript describing iAnnotateSV as part of the Structural Variant Detection framework.
If you use this software in a publication, for now, please cite our website `iAnnotateSV <http://github.com/rhshah/iAnnotateSV>`_.

Acknowledgements
================

I would like to thanks Mike Lawrence from Broad Institute for sharing his code and Michael Berger for his insights into the dRanger_annotate tool.

Required Packages
=================
We require that you install:

:python: `v3.10 <https://www.python.org/downloads/release/>`_
:pandas: `v2.2.2 <http://pandas.pydata.org/>`_
:biopython: `v1.84 <http://biopython.org/wiki/Main_Page>`_
:Pillow: `v10.4.0 <https://pypi.python.org/pypi/Pillow/>`_
:openpyxl: `v3.1.5 <https://pypi.python.org/pypi/openpyxl/>`_
:reportlab: `v3.6.13 <https://pypi.python.org/pypi/reportlab/>`_
:coloredlogs: `v15.0.1 <https://pypi.python.org/pypi/coloredlogs>`_

Utilities
=========

`Generate Fusion Peptides <./generate_fusion_peptides/README.md>`_ - Helen Xie

Quick Usage
===========

To run the tests (from a clone of the repository, after `poetry install`): ``python -m pytest tests -q``.

Else To Run:
            * If you want to run with default options:
            
            ``python /path/to/iAnnotateSV.py -i svFile.txt -ofp outputfilePrefix -o /path/to/output/dir -r hg19 -d 3000``
            
            * If you want to run with your own transcripts:
            
            ``python /path/to/iAnnotateSV.py -i svFile.txt -ofp outputfilePrefix -o /path/to/output/dir -r hg19 -d 3000 -c canonicalTranscripts.txt``
            
            * If you want to run with your own transcripts & make plots (making plots is a test module only):
            
            ``python path/to/iAnnotateSV.py -i svFile.txt -ofp outputfilePrefix -o /path/to/output/dir -r hg19 -d 3000 -c canonicalTranscripts.txt -u uniprot.txt -p``

::
    
    usage: iAnnotateSV.py [options]

    Annotate SV based on a specific human reference

    options:
      -h, --help            show this help message and exit
      -v, --verbose         make lots of noise [default]
      -r hg19, --refFileVersion hg19
                            Which human reference file to be used, hg18,hg19 or
                            hg38
      -rf hg19.sv.table.txt, --refFile hg19.sv.table.txt
                            Human reference file location to be used
      -ofp test, --outputFilePrefix test
                            Prefix for the output file
      -o /somedir, --outputDir /somedir
                            Full Path to the output dir
      -i svfile.txt, --svFile svfile.txt
                            Location of the structural variants file to annotate
      -d 3000, --distance 3000
                            Distance used to extend the promoter region
      -a, --autoSelect      Auto Select which transcript to be used[default]
      -c canonicalExons.txt, --canonicalTranscripts canonicalExons.txt
                            Location of canonical transcript list for each gene.
                            Use only if you want the output for specific
                            transcripts for each gene. A file with an id column
                            lists one transcript per breakpoint instead (the SV
                            file then needs id1 and id2 columns).
      -p, --plotSV          Plot the structural variant in question
      -u uniprot.txt, --uniprotFile uniprot.txt
                            Location of UniProt list contain information for
                            protein domains. Use only if you want to plot the
                            structural variant
      -rr RepeatRegionFile.tsv, --repeatFile RepeatRegionFile.tsv
                            Location of the Repeat Region Bed File
      -dgv DGvFile.tsv, --dgvFile DGvFile.tsv
                            Location of the Database of Genomic Variants Bed File
      -cc CosmicConsensus.tsv, --cosmicConsensusFile CosmicConsensus.tsv
                            Location of the Cosmic Consensus TSV file
      -cct cosmic_fusion_counts.tsv, --cosmicCountsFile cosmic_fusion_counts.tsv
                            Location of the Cosmic Counts TSV file
      --rna                 RNA breakpoints: a breakpoint on an exon boundary is
                            reported as a junction (use with an Ensembl reference)
      --no-external         Skip the repeat, DGV, COSMIC and kinase-domain
                            annotations; write only the _functional.txt file


RNA fusions
-----------

* Run with ``--rna --no-external -r hg38 -rf iAnnotateSV/data/references/ensembl_hg38.sv.table.txt.gz``.
  With ``--no-external`` only ``_functional.txt`` is written (with ``-c`` its two kinase-domain columns are empty).
* Positions are the exon-boundary bases, as STAR-Fusion and Arriba report them.
* Strands: the 5' partner has ``str = 0`` if its gene is on ``+``, else ``1``; the 3' partner has ``str = 1`` if
  ``+``, else ``0``.
* Without ``--no-external``, an hg38 run also writes the ``_Annotated`` files; their repeat and DGV columns (and,
  with ``-c``, the kinase-domain columns) stay empty, with one warning per missing file, until hg38 data is added
  (roadmap L4).

Input file format is a tab-delimited file containing:

chr1  pos1  str1  chr2  pos2  str2

as the header and where:

* **chr1:** Its the chromosome name for first break point [1,2,3,4,5,6,7 etc..],
* **pos1:** Its the chromosome loaction for first break point [1-based],
* **str1:** Its the read direction for the first break point [0=top/plus/reference, 1=bottom/minus/complement],
* **chr2:** Its the chromosome name for second break point [1,2,3,4,5,6,7 etc..],
* **pos2:** Its the chromosome loaction for second break point [1-based],
* **str2:** Its the read direction for the second break point [0=top/plus/reference, 1=bottom/minus/complement], 

Output file will is a tab-delimited file containing:

chr1  pos1  str1  chr2  pos2  str2  gene1 transcript1 site1 gene2 transcript2 site2 fusion

as the header and where:

* **chr1** : Its the chromosome name for first break point [1,2,3,4,5,6,7 etc..],
* **pos1** : Its the chromosome loaction for first break point [1-based],
* **str1** : Its the read direction for the first break point [0=top/plus/reference, 1=bottom/minus/complement],
* **chr2** : Its the chromosome name for second break point [1,2,3,4,5,6,7 etc..],
* **pos2** : Its the chromosome loaction for second break point [1-based],
* **str2** : Its the read direction for the second break point [0=top/plus/reference, 1=bottom/minus/complement],
* **gene1** : Gene for the first break point,
* **transcript1** : Transcript used for the first breakpoint,
* **site1** : Explanation of the site where the first breakpoint occurs [Example=>Intron of EWSR1(+):126bp after exon 10],
* **kinase_domain1** (with ``-c`` only, after **site1**) : Explanation of the site where the first breapoint involves a Kinase Domain or not[Example=>Partial Kinase Domain Included]
* **gene2** : Gene for the second break point,
* **transcript2** : Transcript used for the second breakpoint,
* **site2** : Explanation of the site where the second breakpoint occurs [Example=>Intron of ERG(-):393bp after exon 4],
* **kinase_domain2** (with ``-c`` only, after **site2**) : Explanation of the site where the second breapoint involves a Kinase Domain or not[Example=>Partial Kinase Domain Included]
* **fusion** : Explanation if the evnet leads to fusion or not. [Example=>Protein Fusion: in frame  {EWSR1:ERG}]
* **Cosmic_Fusion_Counts** : Number of Counts for the Events from Cosmic Fusion Results
* **repName-repClass-repFamily:-site1** : Repeat Region Annotation for site 1
* **repName-repClass-repFamily:-site2** : Repeat Region Annotation for site 2
* **CC_Chr_Band** : Cosmic Cancer Census Chromosome Band
* **CC_Tumour_Types(Somatic)** : Cosmic Cancer Census Tumor Type in Somatic Samples
* **CC_Cancer_Syndrome** : Cosmic Cancer Census Cancer Syndrome the genes are related to.
* **CC_Mutation_Type** : Cosmic Cancer Census Mutation Types the Genes are related to.
* **CC_Translocation_Partner** : Cosmic Cancer Census Translocation Partners for the gene.
* **DGv_Name-DGv_VarType-site1** : Database of Genomic Variants annotation for site 1
* **DGv_Name-DGv_VarType-site** : Database of Genomic Variants annotation for site 2

**site1** and **site2** take one of these forms, where ``GENE(s)`` is the gene with its strand and ``X`` a distance such as ``126bp``:

* ``Exon N of GENE(s)``
* ``Intron of GENE(s):X before exon N`` or ``Intron of GENE(s):X after exon N``
* ``Junction of GENE(s): before exon N`` or ``Junction of GENE(s): after exon N``: with ``--rna``, a breakpoint on the edge of an exon that faces an intron, inside the coding region (``cdsStart`` to ``cdsEnd``); the edge of a UTR exon keeps its UTR text, and the outer edges of the first and last exon stay ``Exon N``
* ``3'-UTR of GENE(s):X after coding stop`` and ``5'-UTR of GENE(s):X before coding start``
* ``IGR: X before GENE(s)`` or ``IGR: X after GENE(s)``: an intergenic breakpoint, named by the nearest transcript; ``before`` means the breakpoint lies X before that transcript's start, ``after`` X past its end, in genome coordinates whatever the strand

A breakpoint on a chromosome outside chr1-22, X and Y (such as ``MT``), or on one with no transcripts in the reference, gets ``-`` as its gene, transcript and site, and the row's **fusion** is ``-``.

:Example Plot:
   
          .. image:: images/EWSR1-chr22_29688289_ERG-chr21_39775034_Translocation.jpg
                 :height: 300px
                 :width: 300px
                 :scale: 100 %
                 :alt: Image of EWSR1-ERG Fusion
                 :align: center
          
The above plot shows the following:

* There are three tracks for each break point. The first three tracks belong to breakpoint 1 and second three tracks belong to breakpoint 2.

* Thre three tracks are:
   * Gene Model Track:
      * Displays **Exons** as **brown** and there direction with exons in arrow formation. 
      * In **orange** it displays the **breakpoint description**.
   * Alignment Track:
      * Displays the direction of the reads for the breakpoint. Also displays the **co-ordinate** in **Purple.**
      * Read in **Positive** direction are **Blue** and **Negative** direction are **Red**
   * Protein Domain Track:
      * Displays the **Protein Domain** as **green boxes** with there names in green.
               
Output file name for plot is Gene1-Chromosome1_Position1_Gene2-Chromosome2_Position2_EventType.jpg
All the Outputs are written into a folder called **iAnnotateSVplots** in the given output directory


Please look at examples of input  and output files in /data/test directory where:
/data/test/testData.txt is the input file
/data/test/testResult.txt is the output file

The refFileVersion are automaticslly chosen from /data/references. **But caution this is only tested on hg19**. All these files are created using UCSC table browser.

The example for canonical transcripts can be also found in /data/canonicalInfo. In general the file is tab-delimited containing:

Gene  Transcripts

as the headers where:

* **Gene** : Gene symobol should match the gene name from  /data/references file.
* **Transcripts** : Transcripts is a particular transcript that you are interested in using instead of auto-selection. A trailing version (``.14``) is ignored on both sides; otherwise the match is exact.

A file with a header line holding an ``id`` column (any case) is read as a breakpoint file instead, one transcript per breakpoint:

gene  transcript  id

where:

* **gene** : Gene symbol, for the reader of the file; the match uses the transcript and the id only.
* **transcript** : The transcript to use for the breakpoint with this id. A trailing version (``.14``) is ignored on both sides; otherwise the match is exact.
* **id** : Free text such as ``fusion_1A``, read as a string, so ``001`` and ``1`` stay different.

The file needs all three columns and lists each id once; otherwise the run stops with an error naming the file (and the repeated ids). The SV file then needs two more columns, ``id1`` and ``id2``, the ids of the first and second breakpoint (a run without them stops with an error). A breakpoint whose id is not in the file, or whose transcript does not overlap the breakpoint, falls back to the lowest-zone rule used when no gene is listed; a warning names the id or the transcript.

The file for hg19 uniprot is created using UCSC table browser (Uniprot spAnnot track). The file for hg19 is in /data/UcscUniprotdomainInfo

iAnnotateSV package
===================

Module ``iAnnotateSV`` contents
-------------------------------


.. automodule:: iAnnotateSV
    :members:
    :undoc-members:
    :show-inheritance:
 
Submodules
----------

``AnnotateEachBreakpoint`` module
---------------------------------

.. automodule:: iAnnotateSV.AnnotateEachBreakpoint
    :members: AnnotateEachBreakpoint
    :undoc-members:
    :show-inheritance:
- This module will annotate each breakpoint taking in:
   * **chr** : chromosome for the event,
   * **pos** : position in the chromosome for the event,
   * **str** : direction of the reads for the event[either 0 or 1],
   * **referenceDataframe** : a pandas data-frame that will store reference information
   * **autoSelect** : true without ``-c``: pick one transcript (``FindATranscript``); false: describe every overlapping transcript (``FindAllTranscripts``)
   * **rnaJunction** : true with ``--rna``: a breakpoint on an exon edge facing an intron is a junction
   :Example:

        ``AnnotateEachBreakpoint(chr1,pos1,str1,refDF,autoSelect,rnaJunction=False)``

``FindATranscript`` function
----------------------------

.. autofunction:: iAnnotateSV.FindTranscript.FindATranscript

- This module will automatically find the highest preference transcript based on input:
   * **queryDF** : Its a dataframe with 
            * **c** = zone: 1=exon, 2=intron, 3=3'-UTR, 4=5'-UTR, 5=promoter
            * **d,e** = for exons: which one, and how far
            * **d1,d2,e1,e2** = for introns: between which exons and how far?
            * **f** = for introns: how many bases in the partially completed codon?,
   * **referenceDataframe** : a pandas data-frame that will store reference information
   :Example:
   
        ``FindATranscript(queryDF,refDF)``

``FindAllTranscripts`` function
-------------------------------

.. autofunction:: iAnnotateSV.FindTranscript.FindAllTranscripts

- This module will find all transcripts based on input:
   * **queryDF** : Its a dataframe with 
            * **c** = zone: 1=exon, 2=intron, 3=3'-UTR, 4=5'-UTR, 5=promoter
            * **d,e** = for exons: which one, and how far
            * **d1,d2,e1,e2** = for introns: between which exons and how far?
            * **f** = for introns: how many bases in the partially completed codon?,
   * **referenceDataframe** : a pandas data-frame that will store reference information
   :Example:
   
        ``FindAllTranscripts(queryDF,refDF)``

``SiteDescription`` module
--------------------------

.. automodule:: iAnnotateSV.SiteDescription
    :members: describe_site, SiteAnnotation
    :undoc-members:
    :show-inheritance:
- This module writes the site text, intron number and intron frame of one breakpoint in one transcript. ``FindATranscript`` and ``FindAllTranscripts`` both call it, so the two modes describe a site the same way:
   * **coord** : the transcript's row of the table ``AnnotateEachBreakpoint`` builds (zone, distances, exon numbers, intron frame, junction flag),
   * **tx** : the transcript's row of the reference table
   :Example:

        ``describe_site(coord,tx)`` returns ``SiteAnnotation(gene,transcript,desc,zone,strand,intronnum,intronframe)``

``FindCanonicalTranscript`` module
----------------------------------

.. automodule:: iAnnotateSV.FindCanonicalTranscript
    :members:
    :undoc-members:
    :show-inheritance:
- This module will Finad a canonical transcript based on the input for main function and output of FindAllTranscripts:
   * **geneList** : List of genes [this will normally be list with same names] for the Structural Variant in question,
   * **transcriptList** : List of transcripts for the Structural Variant in question,
   * **siteList** : direction of the site for the event[either 0 or 1],
   * **zoneList** : different zones in which the event can occur [zone: 1=exon, 2=intron, 3=3'-UTR, 4=5'-UTR, 5=promoter]
   * **strandList** : direction of the read for the event[either 0 or 1],
   * **intronnumList** : Which intron the event occurs if the event is in intron for each transcript,
   * **intronframeList** : What is the frame of the intron where the event is occuring for each transcript. 
   * **ctDict** : a dictionary containing the canonical transcript information for each gene. [Gene=>Transcript]
   * **bkpTx** : optional (gene, transcript) listed for this breakpoint in a breakpoint transcript file; it wins over ``ctDict``.
   :Example:
   
        ``FindCT(geneList,transcriptList,siteList,zoneList,strandList,intronnumList,intronframeList,ctDict,bkpTx=None)``

``PredictFunction`` module
--------------------------

.. automodule:: iAnnotateSV.PredictFunction
    :members:
    :undoc-members:
    :show-inheritance:
- This module will predict the function of each annotated breakpoint
- It takes two pandas series which has following information:
      * **gene** : Gene for the event,
      * **transcript** : Transcript used for the event,
      * **site** : Explanation for site where the event occurs,
      * **zone** : Where does the event occur [ 1=exon, 2=intron, 3=3'-UTR, 4=5'-UTR, 5=promoter ],
      * **strand** : Direction of the transcript,
      * **str** : Direction of the read,
      * **intronnum** : Which intron the event occurs if the event is in intron,
      * **intronframe** : What is the frame of the intron where the event is occuring. 
      :Example:
      
        ``ann1S = pandas.Series([gene1,transcript1,site1,zone1,strand1,str1,intronnum1,intronframe1],index=['gene1', 'transcript1', 'site1', 'zone1', 'txstrand1', 'readstrand1', 'intronnum1','intronframe1'])``
        
        ``ann2S = pandas.Series([gene2,transcript2,site2,zone2,strand2,str2,intronnum2,intronframe2],index=['gene2', 'transcript2', 'site2', 'zone2', 'txstrand2', 'readstrand2', 'intronnum2','intronframe2'])``
        
        So **ann1S** & **ann2S** are series that will go to PredictFunctionForSV()
        
        ``PredictFunctionForSV(ann1S,ann2S)``

``AnnotationForKinaseDomain`` module
------------------------------------

.. automodule:: iAnnotateSV.AnnotationForKinaseDomain
    :members: run
    :undoc-members:
    :show-inheritance:
- This module runs only with ``-c``. It adds **kinase_domain1** and **kinase_domain2**, which say whether each partner keeps its kinase domain, from the UniProt domain file of the build:
   * **svDFA** : the annotated structural variants,
   * **refPath**, **ctPath**, **allctPath**, **upPath** : the reference table, the ``-c`` file, the file of all canonical transcripts and the UniProt file; with no UniProt file both columns stay empty,
   * **bkpMode** : true for a breakpoint transcript file; each row then uses its own **transcript1** and **transcript2**
   :Example:

        ``run(svDFA,refPath,ctPath,allctPath,upPath,verbose,bkpMode=False)``

``AddExternalAnnotations`` module
---------------------------------

.. automodule:: iAnnotateSV.AddExternalAnnotations
    :members: ReadSVFile
    :undoc-members:
    :show-inheritance:
- This module will annotate each breakpoint for Repeat Region, Database of Genomic Variants and Cosmic Census taking in:
   * **repeat region file** : Repeat Track from UCSC in tab-delimited format (see: ``/data/repeat_region/hg19_repeatRegion.tsv``),
   * **data base of genimic variant file** : DGv in tab-delimited format (see: ``/data/database_of_genomic_variants/hg19_DGv_Annotation.tsv``),
   * **cosmic census file** : cosmic census file from sanger (see: ``/data/cosmic/cancer_gene_census.tsv``),
   * **cosmic fusion counts file** : cosmic fusion counts file from from cosmic fusion export (see: ``/data/cosmic/cosmic_fusion_counts.tsv``),
   * **structural variants file** : File containing the breakpoint information,
   * **output prefix** : Output Prefix for the output files (.xlsx,.json,.txt),
   * **output directory** : Directory where the output needs to be written
   * Every file given must exist; ``--missing-ok`` reads a missing repeat (``-r``) or DGv (``-d``) file as empty instead. ``iAnnotateSV.py`` passes it, for builds such as hg38 that lack those files.
   :Example:
   
		``makeCommandLineForAEA = "-r " + repeatregionFilePath + " -d " + dgvFilePath + " -c " + ccFilePath + " -cct " + cctFilePath + " -s " + svFilePath + " -ofp AnnotatedSV" + " -o " + outputDir``
		
 		``AddExternalAnnotations.main(makeCommandLineForAEA)``

``AnnotateForRepeatRegion`` module
----------------------------------

.. automodule:: iAnnotateSV.AnnotateForRepeatRegion
    :members: ReadRepeatFile,AnnotateRepeatRegion
    :undoc-members:
    :show-inheritance:
- This module has two submodules will read and annotate each breakpoint for Repeat Region
	1. **ReadRepeatFile**
		
		* This will read a tab-delimited file into a panadas dataframe
	2. **AnnotateRepeatRegion**
		
		* This is will annotate the breakpoints for repeat region.
		
		:Example:
		
			``AnnotateRepeatRegion(verbose, count, svObject, repeatregionDict)``
			

``AnnotateForDGv`` module
-------------------------

.. automodule:: iAnnotateSV.AnnotateForDGv
    :members: ReadDGvFile,AnnotateDGv
    :undoc-members:
    :show-inheritance:
- This module has two submodules will read and annotate each breakpoint for Database of Genomic Variants
	1. **ReadDGv**
		
		* This will read a tab-delimited file into a panadas dataframe
	2. **AnnotateDGv**
		
		* This is will annotate the breakpoints for Database of Genomic Variants.
		:Example:
		
			``AnnotateDGv(verbose, count, svObject, dgvDict)``
			

``AnnotateForCosmic`` module
----------------------------

.. automodule:: iAnnotateSV.AnnotateForCosmic
    :members: AnnotateFromCosmicCensusFile,AnnotateFromCosmicFusionCountsFile
    :undoc-members:
    :show-inheritance:
- This module will annotate each breakpoint for Cosmic Census
		
		:Example:
		
			``AnnotateFromCosmicCensusFile(comic_census_filename, verbose, count, svObject)``
		
		:Example:
			
			``AnnotateFromCosmicFusionCountsFile(cosmic_fusion_counts_filename, verbose, count, svObject)``
		

``helper`` module
-----------------

.. automodule:: iAnnotateSV.helper
    :members: ReadFile,ExtendPromoterRegion,bp2str
    :undoc-members:
    :show-inheritance:
- This module has multiple functions
   1. **ReadFile()**
   
      * This will read a tab-delimited file into a panadas dataframe
   2. **ExtendPromoterRegion()**
   
      * This will extend the promoter region to a given length
   3. **bp2str()**
   
      * This will convert base pair information to string information

      
``VisualizeSV`` module
----------------------

.. automodule:: iAnnotateSV.VisualizeSV
    :members: 
    :undoc-members:
    :show-inheritance:
- This module will annotate each breakpoint taking in:
   * **svDataFrame** : Annotated structural variants dataframe obtained from the PredictFunction module,
   * **referenceDataFrame** : a pandas data-frame that will store reference information,
   * **uniprotDataFrame** : making a dataframe from the uniprot data.
   * **args** : This has all the arguments that are generated from iAnnotateSV module
   :Example:
   
        ``VisualizeSV(svDataFrame,referenceDataFrame,uniprotDataFrame,args)``
   
   :Example Plot:
   
          .. image:: images/EWSR1-chr22_29688289_ERG-chr21_39775034_Translocation.jpg
                 :height: 300px
                 :width: 300px
                 :scale: 100 %
                 :alt: Image of EWSR1-ERG Fusion
                 :align: center
      
``iAnnotateSV`` main function
-----------------------------

.. automodule:: iAnnotateSV.iAnnotateSV
    :members: processSV
    :undoc-members:
    :show-inheritance:
- This module is the driver module, it takes user information and runs all other module to produce proper structural variant annotation 

Its options are listed in the usage under Quick Usage above (``iAnnotateSV.py -h`` prints them).
