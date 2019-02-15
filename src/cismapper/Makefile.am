cismappersharedlibdir=$(pkglibir)
cismappersharedlib_SCRIPTS = Shared.dll
cismappersharedlib_references = \
  -r:System \
	-r:System.xml \
	-r:System.xml.Linq
cismappersharedlib_sources = \
	Shared/Properties/AssemblyInfo.cs \
	Shared/Args.cs \
	Shared/Base.cs \
	Shared/ConfigBase.cs \
	Shared/ConfigBase.cs \
	Shared/ITaskExecutor.cs \
	Shared/IUnknown.cs \
	Shared/RegressionConfig.cs

Shared.dll: $(cismappersharedlib_sources)
	$(MCS) $(cismappersharedlib_references) -target:library -out:$@ $^ 

cismappertoolslibdir=$(pkglibir)
cismappertoolslib_SCRIPTS = Tools.dll
cismappertoolslib_references = \
  -r:System 
cismappertoolslib_sources = \
	Tools/Properties/AssemblyInfo.cs \
	Tools/Stats.cs \
	Tools/Utilities.cs
cismappertoolslib_extra = Tools/RegressionHelpers.R

Tools.dll: $(cismappertoolslib_sources)
	$(MCS) $(cismappertoolslib_references) -target:library -out:$@ $^ 

cismapperdatalibdir=$(pkglibir)
cismapperdatalib_SCRIPTS = Data.dll
cismapperdatalib_references = \
	-r:Shared.dll \
  -r:System \
	-r:Tools.dll
cismapperdatalib_sources = \
	Data/Properties/AssemblyInfo.cs \
	Data/AxisDescription.cs \
	Data/Calculations.cs \
	Data/FactorDescription.cs \
	Data/Functions.cs \
	Data/OutputFiles.cs \
	Data/PlotDescription.cs \
	Data/Plots.cs \
	Data/R.cs \
	Data/Regression.cs \
	Data/Stats.cs \
	Data/Tables.cs

Data.dll: Shared.dll Tools.dll $(cismapperdatalib_sources)
	$(MCS) $(cismapperdatalib_references) -target:library -out:$@ $(cismapperdatalib_sources)

cismappergenomicslibdir=$(pkglibir)
cismappergenomicslib_SCRIPTS = Genomics.dll
cismappergenomicslib_references = \
	-r:Data.dll \
	-r:Shared.dll \
  -r:System \
	-r:Tools.dll
cismappergenomicslib_sources = \
	Genomics/Properties/AssemblyInfo.cs \
	Genomics/Alphabets.cs \
	Genomics/BedExpressionFile.cs \
	Genomics/BedFile.cs \
	Genomics/CuffDiffFile.cs \
  Genomics/FastqEntry.cs \
  Genomics/FastqParser.cs \
  Genomics/Genomics.cs \
  Genomics/GtfExpressionFile.cs \
  Genomics/GtfGencodeFile.cs \
  Genomics/GtfLinkingFile.cs \
  Genomics/IAnnotation.cs \
  Genomics/IExpressionData.cs \
  Genomics/JunctionFile.cs \
  Genomics/KmerCollection.cs \
  Genomics/LocusRegulatoryMap.cs \
  Genomics/MapLink.cs \
  Genomics/MapLinkFilter.cs \
  Genomics/RegulatoryMap.cs \
  Genomics/Trie/Trie.cs \
  Genomics/Trie/TrieNode.cs \
  Genomics/TRFScorer.cs \
  Genomics/TssRegulatoryMap.cs

Genomics.dll: Data.dll Shared.dll Tools.dll $(cismappergenomicslib_sources)
	$(MCS) $(cismappergenomicslib_references) -target:library -out:$@ $(cismappergenomicslib_sources)

cismapperanalyseslibdir=$(pkglibir)
cismapperanalyseslib_SCRIPTS = Analyses.dll
cismapperanalyseslib_references = \
	-r:Data.dll \
	-r:Genomics.dll \
	-r:Shared.dll \
  -r:System 
cismapperanalyseslib_sources = \
	Analyses/Properties/AssemblyInfo.cs \
	Analyses/BaseAnalysis.cs \
	Analyses/BaseData.cs \
	Analyses/BaseMapData.cs \
	Analyses/BrowserTrackFromMap.cs \
	Analyses/ChIPSeqPeakBias.cs \
	Analyses/ConvertContactsToMap.cs \
	Analyses/ConvertMapToGenes.cs \
	Analyses/ConvertMapToScoredRegionPairs.cs \
	Analyses/CorrelationMapBuilder.cs \
	Analyses/CorrelationMapEligibleGenes.cs \
	Analyses/Elements/AnalysisElement.cs \
	Analyses/Elements/LocusFileElement.cs \
	Analyses/Elements/MapFileElement.cs \
	Analyses/IAnalysisExecutor.cs \
	Analyses/MapBuilder.cs \
	Analyses/MapFilter.cs \
	Analyses/MapStats.cs \
	Analyses/MergeCorrelationAndNullMaps.cs \
	Analyses/NullMapBuilder.cs \
	Analyses/PredictElements.cs \
	Analyses/PredictLinks.cs \
	Analyses/PredictTargets.cs \
	Analyses/PredictionBase.cs

Analyses.dll: Data.dll Genomics.dll Shared.dll Tools.dll $(cismapperanalyseslib_sources)
	$(MCS) $(cismapperanalyseslib_references) -target:library -out:$@ $(cismapperanalyseslib_sources)

cismapperdir=$(pkgbindir)
cismapper_SCRIPTS = cismapper.exe
cismapper_sources = \
	CisMapper/AssemblyInfo.cs \
	CisMapper/CisMapper.cs \
	CisMapper/MainClass.cs
cismapper_references = \
  -r:Analyses.dll \
	-r:Data.dll \
	-r:Genomics.dll \
	-r:Microsoft.CSharp \
	-r:Shared.dll \
	-r:System \
	-r:System.core \
	-r:System.Xml \
	-r:System.Xml.Linq \
	-r:Tools.dll
cismapper.exe: Analyses.dll Data.dll Genomics.dll Shared.dll Tools.dll $(cismapper_sources)
	$(MCS) $(cismapper_references) -out:$@ $(cismapper_sources)

EXTRA_DIST = \
 $(cismapperanalyseslib_sources) \
 $(cismapperdatalib_sources) \
 $(cismappergenomicslib_sources) \
 $(cismappersharedlib_sources) \
 $(cismappertoolslib_sources) \
 $(cismapper_sources) 

CLEANFILES = \
	Analyses.dll \
	Data.dll \
	Genomics.dll \
	Shared.dll \
	Tools.dll \
	cismapper.exe

