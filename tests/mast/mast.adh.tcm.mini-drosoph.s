<?xml version='1.0' encoding='UTF-8' standalone='yes'?>
<mast version="4.10.2" release="Fri Sep 11 13:36:30 2015 +1000">
	<command_line><arg>mast</arg><arg>-oc</arg><arg>results/mast18</arg><arg>-nohtml</arg><arg>-nostatus</arg><arg>-df</arg><arg>stdin</arg><arg>-dna</arg><arg>-seqp</arg><arg>meme/meme.adh.tcm</arg><arg>-</arg></command_line>
	<settings strand_handling="combine" max_correlation="0.60" remove_correlated="n" max_seq_evalue="10" adjust_hit="y" max_hit_pvalue="0.0001" max_weak_pvalue="0.0001"/>
	<alphabet name="Protein" like="protein">
		<letter id="A" symbol="A" name="Alanine" colour="0000CC"/>
		<letter id="C" symbol="C" name="Cysteine" colour="0000CC"/>
		<letter id="D" symbol="D" name="Aspartic acid" colour="FF00FF"/>
		<letter id="E" symbol="E" name="Glutamic acid" colour="FF00FF"/>
		<letter id="F" symbol="F" name="Phenylalanine" colour="0000CC"/>
		<letter id="G" symbol="G" name="Glycine" colour="FFB300"/>
		<letter id="H" symbol="H" name="Histidine" colour="FFCCCC"/>
		<letter id="I" symbol="I" name="Isoleucine" colour="0000CC"/>
		<letter id="K" symbol="K" name="Lysine" colour="CC0000"/>
		<letter id="L" symbol="L" name="Leucine" colour="0000CC"/>
		<letter id="M" symbol="M" name="Methionine" colour="0000CC"/>
		<letter id="N" symbol="N" name="Asparagine" colour="008000"/>
		<letter id="P" symbol="P" name="Proline" colour="FFFF00"/>
		<letter id="Q" symbol="Q" name="Glutamine" colour="008000"/>
		<letter id="R" symbol="R" name="Arginine" colour="CC0000"/>
		<letter id="S" symbol="S" name="Serine" colour="008000"/>
		<letter id="T" symbol="T" name="Threonine" colour="008000"/>
		<letter id="V" symbol="V" name="Valine" colour="0000CC"/>
		<letter id="W" symbol="W" name="Tryptophan" colour="0000CC"/>
		<letter id="Y" symbol="Y" name="Tyrosine" colour="33E6CC"/>
		<letter id="X" symbol="X" aliases="*." equals="ACDEFGHIKLMNPQRSTVWY" name="Any amino acid"/>
		<letter id="B" symbol="B" equals="DN" name="Asparagine or Aspartic acid"/>
		<letter id="Z" symbol="Z" equals="EQ" name="Glutamine or Glutamic acid"/>
		<letter id="J" symbol="J" equals="IL" name="Leucine or Isoleucine"/>
	</alphabet>
	<sequence_alphabet name="DNA" like="dna">
		<letter id="A" symbol="A" complement="T" name="Adenine" colour="CC0000"/>
		<letter id="C" symbol="C" complement="G" name="Cytosine" colour="0000CC"/>
		<letter id="G" symbol="G" complement="C" name="Guanine" colour="FFB300"/>
		<letter id="T" symbol="T" aliases="U" complement="A" name="Thymine" colour="008000"/>
		<letter id="N" symbol="N" aliases="X." equals="ACGT" name="Any base"/>
		<letter id="V" symbol="V" equals="ACG" name="Not T"/>
		<letter id="H" symbol="H" equals="ACT" name="Not G"/>
		<letter id="D" symbol="D" equals="AGT" name="Not C"/>
		<letter id="B" symbol="B" equals="CGT" name="Not A"/>
		<letter id="M" symbol="M" equals="AC" name="Amino"/>
		<letter id="R" symbol="R" equals="AG" name="Purine"/>
		<letter id="W" symbol="W" equals="AT" name="Weak"/>
		<letter id="S" symbol="S" equals="CG" name="Strong"/>
		<letter id="Y" symbol="Y" equals="CT" name="Pyrimidine"/>
		<letter id="K" symbol="K" equals="GT" name="Keto"/>
	</sequence_alphabet>
	<translate num_sequence="3" num_motif="1"/>
	<background from="preset" A="0.0699546" C="0.0239885" D="0.03951" E="0.0519956" F="0.0395555" G="0.0736341" H="0.0291186" I="0.0409276" K="0.0518764" L="0.0956673" M="0.0174783" N="0.0321645" P="0.0650602" Q="0.0418006" R="0.0674894" S="0.083534" T="0.0523138" V="0.0592708" W="0.0158565" Y="0.0215879"/>
	<motif_dbs>
		<motif_db source="meme/meme.adh.tcm" last_mod_date="Fri Sep 11 19:36:43 2015">
			<background A="0.110889" C="0.011988" D="0.04995" E="0.0549451" F="0.035964" G="0.0899101" H="0.017982" I="0.0569431" K="0.0519481" L="0.0919081" M="0.026973" N="0.040959" P="0.040959" Q="0.028971" R="0.048951" S="0.0639361" T="0.0569431" V="0.0829171" W="0.00999001" Y="0.026973"/>
		</motif_db>
	</motif_dbs>
	<motifs>
		<motif db="0" id="1" alt="MEME" length="21" nsites="30" evalue="5.2e-122">
			<pos A="-165" C="-274" D="-583" E="-504" F="-3" G="-558" H="-390" I="194" K="-473" L="241" M="-175" N="-469" P="-484" Q="-391" R="-461" S="-415" T="-338" V="94" W="163" Y="-335"/>
			<pos A="-531" C="-359" D="-752" E="-718" F="-463" G="-782" H="-747" I="301" K="-713" L="-122" M="-372" N="-685" P="-697" Q="-696" R="-764" S="-672" T="-462" V="257" W="-666" Y="-595"/>
			<pos A="-377" C="-244" D="-428" E="-457" F="-428" G="-520" H="-360" I="-99" K="-371" L="-456" M="-315" N="-253" P="-430" Q="-313" R="-385" S="-18" T="392" V="-342" W="-401" Y="-449"/>
			<pos A="-580" C="-545" D="-561" E="-628" F="-691" G="346" H="-560" I="-746" K="-609" L="-754" M="-700" N="-528" P="-620" Q="-606" R="-602" S="-546" T="-643" V="-734" W="-581" Y="-645"/>
			<pos A="215" C="242" D="-647" E="-642" F="-608" G="198" H="-566" I="-625" K="-659" L="-637" M="-561" N="-521" P="-482" Q="-521" R="-605" S="18" T="-365" V="-499" W="-584" Y="-628"/>
			<pos A="119" C="-401" D="53" E="-344" F="-588" G="166" H="-290" I="-659" K="-378" L="-651" M="-610" N="89" P="-462" Q="-333" R="-458" S="201" T="-68" V="-611" W="-574" Y="-480"/>
			<pos A="-65" C="119" D="-37" E="-130" F="-349" G="34" H="-142" I="-353" K="159" L="-340" M="-273" N="-162" P="-289" Q="123" R="157" S="200" T="-49" V="-346" W="-324" Y="-272"/>
			<pos A="-197" C="-330" D="-310" E="-372" F="-105" G="327" H="-335" I="-499" K="-354" L="-543" M="-446" N="-266" P="-420" Q="-369" R="-129" S="-289" T="-154" V="-485" W="-372" Y="-424"/>
			<pos A="-187" C="-332" D="-582" E="-556" F="-24" G="-637" H="-502" I="332" K="-521" L="151" M="-208" N="-515" P="-560" Q="-477" R="-546" S="-495" T="-393" V="8" W="-420" Y="-410"/>
			<pos A="-580" C="-545" D="-561" E="-628" F="-691" G="346" H="-560" I="-746" K="-609" L="-754" M="-700" N="-528" P="-620" Q="-606" R="-602" S="-546" T="-643" V="-734" W="-581" Y="-645"/>
			<pos A="-67" C="-306" D="-226" E="-154" F="122" G="-141" H="171" I="-330" K="236" L="64" M="-270" N="-184" P="-308" Q="-100" R="184" S="-57" T="-217" V="-333" W="-326" Y="18"/>
			<pos A="239" C="98" D="-112" E="104" F="-76" G="-150" H="16" I="-311" K="-250" L="-321" M="-259" N="-273" P="-384" Q="-220" R="-286" S="36" T="-223" V="-215" W="-309" Y="-43"/>
			<pos A="-67" C="137" D="-484" E="-406" F="-217" G="-448" H="-290" I="194" K="-373" L="84" M="126" N="-362" P="-395" Q="10" R="-368" S="-302" T="188" V="-3" W="-257" Y="172"/>
			<pos A="260" C="215" D="-486" E="-446" F="-421" G="-324" H="-419" I="-408" K="-449" L="-425" M="-362" N="-423" P="-459" Q="-398" R="-445" S="10" T="-295" V="95" W="-408" Y="-457"/>
			<pos A="-264" C="-285" D="-41" E="85" F="-25" G="-358" H="84" I="61" K="233" L="64" M="-251" N="-176" P="-297" Q="-97" R="157" S="-188" T="-204" V="-119" W="-312" Y="18"/>
			<pos A="43" C="-301" D="37" E="87" F="-338" G="-57" H="223" I="-83" K="-112" L="-6" M="-264" N="-163" P="-287" Q="54" R="128" S="-177" T="24" V="-45" W="151" Y="17"/>
			<pos A="-175" C="129" D="-615" E="-536" F="287" G="-603" H="-405" I="-44" K="-507" L="261" M="-173" N="-508" P="-510" Q="-410" R="-486" S="-463" T="-386" V="-287" W="-329" Y="22"/>
			<pos A="162" C="134" D="-79" E="-390" F="-224" G="-149" H="260" I="83" K="-361" L="17" M="-164" N="-355" P="-395" Q="-301" R="-361" S="-79" T="-234" V="68" W="-261" Y="23"/>
			<pos A="87" C="-309" D="-36" E="148" F="-347" G="-57" H="-140" I="-351" K="200" L="-338" M="-271" N="-161" P="-286" Q="123" R="45" S="16" T="24" V="-343" W="-322" Y="-270"/>
			<pos A="66" C="-307" D="38" E="190" F="-344" G="-346" H="86" I="-349" K="57" L="-7" M="16" N="70" P="-284" Q="123" R="-26" S="16" T="-198" V="-342" W="-320" Y="17"/>
			<pos A="-197" C="-330" D="-310" E="-371" F="-105" G="325" H="-335" I="-499" K="-134" L="-543" M="-445" N="-266" P="-115" Q="-369" R="-358" S="-289" T="-154" V="-485" W="-371" Y="-424"/>
		</motif>
		<motif db="0" id="2" alt="MEME" length="22" nsites="31" evalue="2.3e-120">
			<pos A="-735" C="-508" D="-715" E="-725" F="-189" G="-735" H="-324" I="-566" K="-670" L="-508" M="22" N="-574" P="-668" Q="-545" R="-619" S="-626" T="-645" V="-620" W="-234" Y="512"/>
			<pos A="23" C="286" D="-532" E="-520" F="-521" G="73" H="-463" I="-524" K="-491" L="-545" M="-476" N="-404" P="-41" Q="-430" R="-70" S="274" T="81" V="-138" W="-507" Y="-517"/>
			<pos A="261" C="-61" D="-387" E="-340" F="-317" G="-156" H="-323" I="-139" K="-341" L="-189" M="31" N="-345" P="-432" Q="-310" R="-346" S="91" T="-112" V="-193" W="-306" Y="-355"/>
			<pos A="100" C="-268" D="-596" E="-609" F="-576" G="-417" H="-529" I="-598" K="-590" L="-612" M="-535" N="-455" P="-469" Q="-496" R="-558" S="330" T="118" V="-501" W="-553" Y="-581"/>
			<pos A="-572" C="-446" D="-600" E="-565" F="-643" G="-626" H="-470" I="-557" K="423" L="-622" M="-560" N="-486" P="-552" Q="-478" R="-203" S="-565" T="-529" V="-649" W="-497" Y="-576"/>
			<pos A="211" C="-263" D="-571" E="-562" F="275" G="48" H="-482" I="-515" K="-559" L="-538" M="-480" N="-472" P="-480" Q="8" R="-545" S="-70" T="-357" V="-443" W="265" Y="-441"/>
			<pos A="252" C="-242" D="-594" E="-576" F="73" G="124" H="-522" I="-551" K="-585" L="-565" M="-496" N="-494" P="-481" Q="-488" R="-557" S="12" T="-351" V="-433" W="-528" Y="-572"/>
			<pos A="-71" C="-187" D="-492" E="-414" F="-225" G="-153" H="-298" I="86" K="-381" L="155" M="174" N="-370" P="-403" Q="-316" R="-377" S="-87" T="-243" V="209" W="-266" Y="-255"/>
			<pos A="-68" C="114" D="34" E="117" F="-347" G="-351" H="-143" I="53" K="53" L="-11" M="-271" N="-7" P="-288" Q="51" R="124" S="58" T="20" V="2" W="-324" Y="-271"/>
			<pos A="39" C="-317" D="-41" E="-167" F="-363" G="201" H="166" I="-354" K="-153" L="-144" M="199" N="68" P="-320" Q="-123" R="-214" S="9" T="-59" V="-355" W="-346" Y="-297"/>
			<pos A="-190" C="-360" D="-647" E="-564" F="277" G="-659" H="-454" I="-216" K="-539" L="276" M="38" N="-56" P="-531" Q="-425" R="-507" S="-523" T="-441" V="-319" W="-363" Y="-375"/>
			<pos A="-30" C="125" D="-474" E="-435" F="-20" G="-468" H="-326" I="-205" K="-387" L="-264" M="163" N="-327" P="-416" Q="-323" R="-388" S="144" T="267" V="106" W="-310" Y="-309"/>
			<pos A="-292" C="-340" D="-44" E="207" F="-383" G="-380" H="168" I="-381" K="159" L="-145" M="-301" N="-192" P="-318" Q="119" R="236" S="56" T="-232" V="-374" W="-350" Y="-301"/>
			<pos A="58" C="115" D="-262" E="20" F="-297" G="-69" H="-192" I="-257" K="-176" L="-130" M="-234" N="-24" P="-321" Q="-145" R="-228" S="227" T="136" V="-43" W="-304" Y="9"/>
			<pos A="6" C="-200" D="-497" E="-418" F="-219" G="-470" H="-306" I="-31" K="-386" L="233" M="281" N="-381" P="-405" Q="-315" R="-378" S="-324" T="-67" V="-79" W="151" Y="16"/>
			<pos A="227" C="-245" D="-435" E="-371" F="-483" G="-54" H="-343" I="-468" K="-259" L="-471" M="12" N="-364" P="-445" Q="158" R="203" S="-69" T="-323" V="-393" W="-450" Y="-456"/>
			<pos A="-274" C="-257" D="-247" E="-38" F="66" G="-376" H="78" I="-65" K="88" L="89" M="162" N="-17" P="-316" Q="162" R="123" S="-208" T="-53" V="50" W="-301" Y="17"/>
			<pos A="-164" C="-570" D="209" E="326" F="-592" G="-152" H="-333" I="-531" K="-269" L="-63" M="-459" N="-327" P="-412" Q="34" R="-381" S="-92" T="-80" V="-499" W="-563" Y="-496"/>
			<pos A="-147" C="132" D="-489" E="-410" F="-220" G="-63" H="-295" I="39" K="-377" L="216" M="121" N="-367" P="-399" Q="-311" R="-372" S="-88" T="-241" V="34" W="-262" Y="237"/>
			<pos A="171" C="-280" D="-208" E="-26" F="-344" G="27" H="-150" I="-90" K="49" L="-143" M="-270" N="-171" P="-42" Q="-92" R="150" S="11" T="-204" V="-329" W="-322" Y="10"/>
			<pos A="-136" C="-311" D="-205" E="39" F="-350" G="-62" H="-147" I="-90" K="176" L="-143" M="-275" N="-168" P="285" Q="118" R="40" S="-182" T="19" V="-133" W="-327" Y="-276"/>
			<pos A="-261" C="-300" D="-42" E="81" F="-19" G="-352" H="256" I="-346" K="125" L="-12" M="-269" N="-10" P="-41" Q="48" R="-32" S="11" T="18" V="-341" W="146" Y="261"/>
		</motif>
	</motifs>
	<correlations>
		<correlation idx_a="0" idx_b="1" value="0.34"/>
	</correlations>
	<sequence_dbs>
		<sequence_db source="-" name="stdin" last_mod_date="Fri Sep 11 22:26:08 2015" seq_count="4" residue_count="499297"/>
	</sequence_dbs>
	<sequences>
		<sequence db="0" name="gi|7296683|gb|AE003602.1|AE003602" comment="Drosophila melanogaster genomic scaffold 142000013386043 section 3 of 8, complete sequence" length="297266">
			<score strand="both" combined_pvalue="1.57e-16" evalue="6.3e-16" frame="b"/>
			<seg start="101626">
				<data>
CCCTTACATAATTCTGGATCGGATCATGAATTTCGCGGGCAAAGTGGTCCTTATTACGGGAGCAAGCTCCGGAAT
CGGAGCTGCAACCGCCATTAAGTTTGCCAAGTACGGCGCCTGTCTGGCTCTCAATGGACGCAATGTGGAGAACCT
				</data>
				<hit pos="101675" idx="0" rc="n" pvalue="3.4e-11" match="++++++++++ ++++ +++++" translation="LITGASSGIGAATAIKFAKYG"/>
			</seg>
			<seg start="102901">
				<data>
GCAAGGGCAAGGCTGGTCTGGACTTCTCCGGCAAAGTGGTGCTTATCACGGGCGCAGCCTCCGGGATCGGGGCCG
CCGCGGCGGAGATGTTCTCGAAGCTGGGTGCCTGCCTGGCCCTGGTGGATCGGGAGGAGGAGGGCCTCATATGTG
				</data>
				<hit pos="102942" idx="0" rc="n" pvalue="1.8e-08" match="++++++++++ + ++ + + +" translation="LITGAASGIGAAAAEMFSKLG"/>
			</seg>
			<seg start="103351">
				<data>
TTCGCGCTTTTCCCAATCTGGTGGCCTACAACATGTCCAAGGCGGCGGTGGACCAGTTTACCCGCTCCCTTGCCC
TGGATCTGGGTCCCCAGGGTGTTCGGGTGAATGCGGTCAATCCGGGTGTGATTCGCACCAATCTGCAAAAGGCGG
				</data>
				<hit pos="103377" idx="1" rc="n" pvalue="2.8e-08" match="+ +++++++ ++++++++++++" translation="YNMSKAAVDQFTRSLALDLGPQ"/>
			</seg>
			<seg start="104176">
				<data>
CACCACGACGCTGCAGCTCGGTGATGATTACGCCGGGATTCACGGAGTTCACACGCACACCCTTGGGAGCTAGCT
CCAGAGCCACGCACCTGGTGAACTGATCCACGGCAGCCTTGGAAACATTGTATGCTAAGACTCCGGGAAAGGAAC
				</data>
				<hit pos="104237" idx="1" rc="y" pvalue="2.7e-07" match="+++++++ ++++ ++++++  +" translation="KPALELAVCRTFQDVAAKSVNY"/>
			</seg>
			<seg start="104626">
				<data>
CGGTCTCGTTGAGCTTATCCAAATTCCTGCCCACGATGGTGAGCAGGCCTCCCAGTTTAGCCAAGAGCACCGAAG
TACCCGCTCCAATTCCCGAACTGGCTCCGGTCACGATTATAACTTTATCCTTGAAACTGGGCATGTTGAAGTGAT
				</data>
				<hit pos="104675" idx="0" rc="y" pvalue="4.5e-08" match="+ +++  ++  ++++++++++" translation="GLKALLVSTGAGIGSSAGTVI"/>
			</seg>
			<seg start="105526">
				<data>
GGACTCCTTTGGGGGCCAGTTCCAGGGCTATGCAGGCCGTGAACTGGTCCACCGCTGCCTTAGACACATTGTAGG
				</data>
				<hit pos="105533" idx="1" rc="y" pvalue="6.2e-06" match="+++++++ + ++ ++++++  +" translation="KPALELAICATFQDVAAKSVNY"/>
			</seg>
			<seg start="105901">
				<data>
CGGCCGCCACAATGTTGTCGGCCGTCTCCTTCAGCTTCTCCTCGTTGCGACCCACGATGACCAGGAGCCCTCCGA
GTTTCGCCAAATGGACGGCGGCACTTGCTCCGATGCCGGAGCTGGCGCCGGTAACAATAATCACTTTGTCCTTGA
				</data>
				<hit pos="105971" idx="0" rc="y" pvalue="1.8e-09" match="+ ++++ + + ++++++++++" translation="GLKALHVAASAGIGSSAGTVI"/>
			</seg>
		</sequence>
		<sequence db="0" name="gi|7295475|gb|AE003567.1|AE003567" comment="Drosophila melanogaster genomic scaffold 142000013386050 section 54 of 54, complete sequence" length="104808">
			<score strand="both" combined_pvalue="2.33e-07" evalue="9.3e-07" frame="c"/>
			<seg start="87151">
				<data>
CCTGGAGCCAGGCAGTTGACGCGAATGCCCTCGGGCGCCAGATCCTTGGCGGCTGCCTTGGTCAAGCCAATCAGC
GCGGTCTTGCTGACGGAATAGGCTCCCAGTAGCTATGCGATTAAGATAACGGAGATAAGCATTGAACAACTGAAC
				</data>
				<hit pos="87180" idx="1" rc="y" pvalue="3.0e-08" match="++++++++++++++++ ++ ++" translation="EPALDKAAAKTLGILATKSVSY"/>
			</seg>
		</sequence>
		<sequence db="0" name="gi|7289065|gb|AE002569.1|AE002569" comment="Drosophila melanogaster genomic scaffold 142000013385354, complete sequence" length="12850">
			<score strand="both" combined_pvalue="1.01e-01" evalue="0.41" frame="a"/>
		</sequence>
		<sequence db="0" name="gi|7289301|gb|AE002567.1|AE002567" comment="Drosophila melanogaster genomic scaffold 142000013385554, complete sequence" length="84373">
			<score strand="both" combined_pvalue="3.71e-01" evalue="1.5" frame="a"/>
		</sequence>
	</sequences>
	<runtime host="IMB12-010665" when="Fri Sep 11 22:26:08 2015" cycles="388826" seconds="0.389"/>
</mast>
