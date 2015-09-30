<?xml version='1.0' encoding='UTF-8' standalone='yes'?>
<mast version="4.10.2" release="Wed Mar 25 11:40:43 2015 +1000">
	<command_line><arg>mast</arg><arg>-oc</arg><arg>results/mast14</arg><arg>-nohtml</arg><arg>-nostatus</arg><arg>-df</arg><arg>stdin</arg><arg>-dna</arg><arg>-seqp</arg><arg>meme/meme.adh.oops</arg><arg>-</arg></command_line>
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
		<motif_db source="meme/meme.adh.oops" last_mod_date="Mon Sep 28 16:47:31 2015">
			<background A="0.110889" C="0.011988" D="0.04995" E="0.0549451" F="0.035964" G="0.0899101" H="0.017982" I="0.0569431" K="0.0519481" L="0.0919081" M="0.026973" N="0.040959" P="0.040959" Q="0.028971" R="0.048951" S="0.0639361" T="0.0569431" V="0.0829171" W="0.00999001" Y="0.026973"/>
		</motif_db>
	</motif_dbs>
	<motifs>
		<motif db="0" id="1" alt="MEME" length="29" nsites="33" evalue="3.6e-165">
			<pos A="-715" C="-495" D="-697" E="-690" F="-169" G="-730" H="-301" I="-560" K="-80" L="-505" M="12" N="-548" P="-660" Q="-511" R="-562" S="-603" T="-623" V="-607" W="-214" Y="508"/>
			<pos A="-51" C="240" D="-90" E="-248" F="-333" G="53" H="-232" I="-106" K="-219" L="-337" M="-278" N="-209" P="-72" Q="-192" R="-79" S="276" T="81" V="-153" W="-332" Y="-305"/>
			<pos A="257" C="-64" D="-390" E="-343" F="-320" G="-160" H="-326" I="-144" K="-343" L="-193" M="26" N="-120" P="-436" Q="-313" R="-349" S="86" T="-117" V="-123" W="-309" Y="-358"/>
			<pos A="57" C="116" D="-511" E="-541" F="-503" G="-420" H="-453" I="-532" K="-480" L="-548" M="-469" N="-352" P="-433" Q="-438" R="-470" S="325" T="161" V="-493" W="-484" Y="-492"/>
			<pos A="-432" C="-317" D="-481" E="-429" F="-523" G="-520" H="-342" I="-409" K="413" L="-328" M="-416" N="-348" P="-434" Q="-343" R="-56" S="-432" T="-392" V="-323" W="-374" Y="-452"/>
			<pos A="205" C="-260" D="-558" E="-504" F="282" G="34" H="-354" I="-70" K="-473" L="-331" M="-297" N="-444" P="-475" Q="-1" R="-467" S="-327" T="-334" V="-310" W="255" Y="-222"/>
			<pos A="235" C="-272" D="-630" E="-622" F="68" G="154" H="-557" I="-603" K="-635" L="-616" M="-544" N="-517" P="-44" Q="-518" R="-595" S="5" T="-371" V="-482" W="-571" Y="-615"/>
			<pos A="-79" C="-196" D="-500" E="-423" F="-233" G="-160" H="-307" I="78" K="-390" L="147" M="166" N="-379" P="-411" Q="-325" R="-385" S="-95" T="-251" V="222" W="-274" Y="-264"/>
			<pos A="-75" C="107" D="27" E="110" F="-355" G="-358" H="-150" I="45" K="46" L="-69" M="-279" N="-14" P="-296" Q="44" R="145" S="85" T="61" V="-5" W="-331" Y="-279"/>
			<pos A="33" C="-284" D="-54" E="-168" F="-322" G="176" H="159" I="-291" K="-150" L="-137" M="223" N="56" P="-315" Q="-120" R="-208" S="49" T="-61" V="-125" W="-319" Y="-277"/>
			<pos A="-215" C="-277" D="-532" E="-447" F="216" G="-557" H="-359" I="-167" K="-423" L="288" M="23" N="-96" P="-427" Q="-324" R="-395" S="-412" T="-123" V="-249" W="-310" Y="-327"/>
			<pos A="-89" C="117" D="-466" E="-101" F="-26" G="-476" H="-318" I="-198" K="-376" L="-256" M="155" N="-324" P="-415" Q="-315" R="-380" S="173" T="259" V="99" W="-304" Y="-301"/>
			<pos A="-295" C="-344" D="26" E="181" F="-386" G="-383" H="160" I="-385" K="151" L="-69" M="-305" N="-196" P="-322" Q="112" R="242" S="49" T="-236" V="-378" W="-354" Y="-305"/>
			<pos A="56" C="211" D="-348" E="6" F="-258" G="-72" H="-244" I="-52" K="-256" L="-112" M="-197" N="-40" P="-364" Q="-217" R="-294" S="224" T="101" V="-30" W="-286" Y="10"/>
			<pos A="-3" C="-202" D="-498" E="-419" F="-223" G="-472" H="54" I="-37" K="-388" L="234" M="272" N="-382" P="-407" Q="-317" R="-379" S="-325" T="-74" V="-85" W="143" Y="8"/>
			<pos A="204" C="-307" D="-263" E="-189" F="-396" G="-69" H="-189" I="-390" K="-14" L="-378" M="3" N="-217" P="-51" Q="156" R="193" S="-72" T="-250" V="-369" W="-361" Y="-321"/>
			<pos A="-277" C="-281" D="-236" E="-39" F="57" G="-152" H="158" I="-81" K="39" L="79" M="153" N="-21" P="-313" Q="156" R="145" S="-204" T="-60" V="39" W="-316" Y="8"/>
			<pos A="-164" C="-465" D="216" E="305" F="-496" G="-158" H="-268" I="-472" K="-47" L="-16" M="-396" N="-277" P="-379" Q="31" R="-306" S="-90" T="-81" V="-453" W="-469" Y="-411"/>
			<pos A="-157" C="123" D="-496" E="-418" F="-13" G="-163" H="-303" I="31" K="-385" L="220" M="113" N="-376" P="-406" Q="-318" R="-379" S="-98" T="-251" V="25" W="-270" Y="253"/>
			<pos A="149" C="-311" D="-209" E="33" F="-354" G="22" H="-151" I="-97" K="45" L="-149" M="-278" N="-172" P="-46" Q="-92" R="145" S="50" T="-59" V="-348" W="-330" Y="5"/>
			<pos A="-142" C="-318" D="-208" E="76" F="-356" G="-68" H="-151" I="-97" K="147" L="-150" M="-280" N="-172" P="276" Q="112" R="34" S="-61" T="60" V="-140" W="-332" Y="-280"/>
			<pos A="-268" C="-317" D="-47" E="77" F="-38" G="-150" H="250" I="-359" K="121" L="-18" M="-279" N="-15" P="-46" Q="112" R="-37" S="50" T="13" V="-352" W="139" Y="222"/>
			<pos A="-156" C="-337" D="-229" E="-48" F="-391" G="239" H="-183" I="-396" K="-30" L="-386" M="-318" N="190" P="-329" Q="27" R="74" S="-6" T="-247" V="-151" W="-356" Y="-313"/>
			<pos A="-373" C="-253" D="-409" E="-399" F="-124" G="-294" H="-366" I="345" K="-198" L="-52" M="-101" N="-354" P="-429" Q="-337" R="-205" S="-342" T="-172" V="118" W="-314" Y="-111"/>
			<pos A="-144" C="-290" D="-233" E="-162" F="-327" G="-68" H="73" I="-84" K="85" L="-139" M="-256" N="56" P="-312" Q="-113" R="285" S="-203" T="97" V="1" W="-321" Y="8"/>
			<pos A="-146" C="95" D="-193" E="-330" F="-284" G="-443" H="-265" I="73" K="-338" L="-176" M="-228" N="-167" P="-320" Q="-310" R="-312" S="-198" T="-112" V="308" W="-343" Y="-388"/>
			<pos A="-142" C="-319" D="-207" E="-138" F="-356" G="-68" H="75" I="-360" K="46" L="-347" M="-280" N="302" P="-296" Q="44" R="34" S="113" T="13" V="-5" W="-332" Y="6"/>
			<pos A="6" C="273" D="-480" E="-92" F="-230" G="26" H="-297" I="77" K="-371" L="-32" M="33" N="44" P="-403" Q="-310" R="-372" S="80" T="13" V="130" W="-270" Y="-259"/>
			<pos A="-80" C="124" D="-493" E="-417" F="-13" G="-162" H="-302" I="218" K="-384" L="94" M="-169" N="-50" P="-406" Q="-320" R="-380" S="-96" T="-66" V="176" W="-270" Y="-259"/>
		</motif>
		<motif db="0" id="2" alt="MEME" length="29" nsites="33" evalue="2.3e-159">
			<pos A="-143" C="-322" D="-212" E="-29" F="-360" G="-150" H="75" I="-97" K="323" L="-150" M="-283" N="-174" P="41" Q="159" R="-35" S="-190" T="12" V="-356" W="-334" Y="-283"/>
			<pos A="4" C="107" D="-49" E="-143" F="-348" G="-361" H="74" I="-334" K="44" L="-337" M="-274" N="142" P="-299" Q="-96" R="33" S="-62" T="12" V="208" W="139" Y="-279"/>
			<pos A="184" C="-329" D="-685" E="-629" F="-415" G="-668" H="-559" I="121" K="-607" L="-334" M="17" N="-588" P="-610" Q="-559" R="-621" S="-535" T="7" V="212" W="-519" Y="-487"/>
			<pos A="-171" C="-214" D="-505" E="-425" F="-20" G="-485" H="-317" I="170" K="-395" L="240" M="30" N="-63" P="-411" Q="-320" R="-383" S="-339" T="-272" V="73" W="137" Y="-277"/>
			<pos A="-550" C="-379" D="-769" E="-729" F="-25" G="-791" H="-713" I="277" K="-720" L="-45" M="-344" N="-697" P="-701" Q="-671" R="-752" S="-680" T="-481" V="260" W="-602" Y="-574"/>
			<pos A="-390" C="-251" D="-433" E="-462" F="-434" G="-534" H="-365" I="-109" K="-376" L="-462" M="-320" N="-258" P="-80" Q="-318" R="-390" S="-26" T="386" V="-153" W="-406" Y="-454"/>
			<pos A="-198" C="-346" D="-337" E="-399" F="-504" G="336" H="-361" I="-524" K="-381" L="-566" M="-470" N="-293" P="-442" Q="-394" R="-385" S="-309" T="-423" V="-506" W="-397" Y="-450"/>
			<pos A="205" C="225" D="-615" E="-593" F="-555" G="193" H="-535" I="-551" K="-602" L="-163" M="-503" N="-510" P="-489" Q="-500" R="-570" S="4" T="-361" V="-138" W="-540" Y="-582"/>
			<pos A="131" C="-370" D="36" E="-219" F="-442" G="128" H="-213" I="-456" K="-212" L="-158" M="-382" N="70" P="-370" Q="-181" R="-55" S="181" T="-71" V="-445" W="-421" Y="-359"/>
			<pos A="-30" C="108" D="-48" E="-141" F="-360" G="23" H="-153" I="-364" K="148" L="-351" M="-284" N="-173" P="-299" Q="159" R="146" S="204" T="-60" V="-357" W="-335" Y="-283"/>
			<pos A="-204" C="-337" D="-316" E="-378" F="-112" G="323" H="-341" I="-505" K="-141" L="-549" M="-452" N="-272" P="-427" Q="-375" R="-136" S="-296" T="-74" V="-492" W="-378" Y="-430"/>
			<pos A="-95" C="-361" D="-674" E="-630" F="-24" G="-694" H="-553" I="323" K="-601" L="166" M="-253" N="-591" P="-613" Q="-535" R="-612" S="-561" T="-440" V="-15" W="-460" Y="-460"/>
			<pos A="-327" C="-337" D="-324" E="-386" F="-492" G="331" H="-348" I="-511" K="-368" L="-235" M="-458" N="-280" P="-431" Q="-382" R="-372" S="-66" T="-413" V="-495" W="-385" Y="-437"/>
			<pos A="-30" C="-269" D="-258" E="-186" F="113" G="-153" H="158" I="-74" K="206" L="81" M="-239" N="-213" P="-326" Q="-135" R="191" S="-71" T="-224" V="-281" W="-312" Y="9"/>
			<pos A="237" C="89" D="-43" E="92" F="-86" G="-158" H="5" I="-315" K="-262" L="-325" M="-263" N="-290" P="-394" Q="-233" R="-114" S="27" T="-229" V="-127" W="-314" Y="-339"/>
			<pos A="-79" C="126" D="-496" E="-418" F="-229" G="-460" H="-302" I="183" K="-384" L="95" M="114" N="-373" P="-406" Q="-2" R="-380" S="-314" T="194" V="28" W="-269" Y="160"/>
			<pos A="260" C="176" D="-421" E="-376" F="-354" G="-156" H="-357" I="-340" K="-377" L="-354" M="-293" N="-375" P="-108" Q="-342" R="-381" S="-7" T="-258" V="55" W="-342" Y="-391"/>
			<pos A="-270" C="-314" D="-48" E="76" F="-39" G="-361" H="159" I="86" K="236" L="21" M="-276" N="-175" P="-299" Q="43" R="146" S="-189" T="-211" V="-138" W="-330" Y="6"/>
			<pos A="56" C="-302" D="25" E="75" F="-339" G="-68" H="212" I="-90" K="-130" L="-15" M="8" N="-180" P="-302" Q="41" R="116" S="-193" T="13" V="-2" W="141" Y="7"/>
			<pos A="-177" C="105" D="-501" E="-421" F="238" G="-487" H="-316" I="-44" K="-391" L="257" M="-134" N="-393" P="-406" Q="-19" R="-377" S="-340" T="-87" V="-96" W="-279" Y="-4"/>
			<pos A="151" C="121" D="-87" E="-90" F="-241" G="-159" H="248" I="70" K="-331" L="38" M="-181" N="-340" P="-395" Q="-280" R="-347" S="-10" T="-242" V="54" W="-276" Y="11"/>
			<pos A="75" C="-319" D="-47" E="137" F="-356" G="-68" H="-150" I="-361" K="189" L="-347" M="5" N="-170" P="-296" Q="112" R="117" S="5" T="13" V="-353" W="-332" Y="-279"/>
			<pos A="55" C="-318" D="27" E="179" F="-355" G="-357" H="159" I="-360" K="88" L="-69" M="94" N="59" P="-295" Q="112" R="34" S="6" T="-209" V="-352" W="-331" Y="6"/>
			<pos A="-204" C="-337" D="-127" E="-377" F="-112" G="318" H="-341" I="-505" K="-141" L="-549" M="-452" N="-272" P="-122" Q="-374" R="-52" S="-296" T="-161" V="-492" W="-378" Y="-430"/>
			<pos A="225" C="-108" D="-325" E="-105" F="68" G="-158" H="-257" I="-288" K="-22" L="-98" M="-250" N="-282" P="-384" Q="-221" R="-102" S="31" T="-229" V="-121" W="98" Y="106"/>
			<pos A="-75" C="-318" D="-47" E="-137" F="-40" G="-68" H="159" I="-97" K="236" L="-69" M="-279" N="59" P="-295" Q="44" R="117" S="6" T="-59" V="-140" W="140" Y="-279"/>
			<pos A="-87" C="-128" D="-183" E="-333" F="-280" G="-444" H="-48" I="62" K="-340" L="-91" M="-224" N="-156" P="-324" Q="-310" R="-315" S="-121" T="-179" V="302" W="-338" Y="-375"/>
			<pos A="-24" C="87" D="-419" E="-130" F="75" G="-116" H="-283" I="-16" K="-360" L="-127" M="-194" N="-363" P="-359" Q="-314" R="-344" S="-55" T="-19" V="271" W="-299" Y="-305"/>
			<pos A="6" C="-192" D="-493" E="-415" F="-11" G="-69" H="-301" I="78" K="-81" L="174" M="-170" N="-49" P="-406" Q="-318" R="-378" S="-94" T="-246" V="162" W="-269" Y="-259"/>
		</motif>
	</motifs>
	<correlations>
		<correlation idx_a="0" idx_b="1" value="0.29"/>
	</correlations>
	<sequence_dbs>
		<sequence_db source="-" name="stdin" last_mod_date="Mon Sep 28 17:39:49 2015" seq_count="4" residue_count="499297"/>
	</sequence_dbs>
	<sequences>
		<sequence db="0" name="gi|7296683|gb|AE003602.1|AE003602" comment="Drosophila melanogaster genomic scaffold 142000013386043 section 3 of 8, complete sequence" length="297266">
			<score strand="both" combined_pvalue="6.68e-24" evalue="2.7e-23" frame="b"/>
			<seg start="101626">
				<data>
CCCTTACATAATTCTGGATCGGATCATGAATTTCGCGGGCAAAGTGGTCCTTATTACGGGAGCAAGCTCCGGAAT
CGGAGCTGCAACCGCCATTAAGTTTGCCAAGTACGGCGCCTGTCTGGCTCTCAATGGACGCAATGTGGAGAACCT
				</data>
				<hit pos="101666" idx="1" rc="n" pvalue="2.4e-13" match="+++++++++++++ ++++ ++++++   +" translation="KVVLITGASSGIGAATAIKFAKYGACLAL"/>
			</seg>
			<seg start="102076">
				<data>
CAATGGGATTCGCTCCTTCCCTGGCGTTCTGGCCTACAACATATCCAAAATGGGAGTGGATCAGTTCACCCGCTG
TGTGGCGTTGGAGCTGGCTGCCAAGGGTGTGCGCGTGAACTGCGTGAATCCCGGCGTGACGGTCACCAATCTGCA
				</data>
				<hit pos="102110" idx="0" rc="n" pvalue="4.8e-10" match="+  ++ +++ ++++ +++++ ++++++++" translation="YNISKMGVDQFTRCVALELAAKGVRVNCV"/>
			</seg>
			<seg start="102901">
				<data>
GCAAGGGCAAGGCTGGTCTGGACTTCTCCGGCAAAGTGGTGCTTATCACGGGCGCAGCCTCCGGGATCGGGGCCG
CCGCGGCGGAGATGTTCTCGAAGCTGGGTGCCTGCCTGGCCCTGGTGGATCGGGAGGAGGAGGGCCTCATATGTG
				</data>
				<hit pos="102933" idx="1" rc="n" pvalue="1.2e-11" match="+++++++++++++ + ++++ + ++   +" translation="KVVLITGAASGIGAAAAEMFSKLGACLAL"/>
			</seg>
			<seg start="103351">
				<data>
TTCGCGCTTTTCCCAATCTGGTGGCCTACAACATGTCCAAGGCGGCGGTGGACCAGTTTACCCGCTCCCTTGCCC
TGGATCTGGGTCCCCAGGGTGTTCGGGTGAATGCGGTCAATCCGGGTGTGATTCGCACCAATCTGCAAAAGGCGG
				</data>
				<hit pos="103377" idx="0" rc="n" pvalue="1.2e-13" match="+ +++++++ +++++++++++++++++++" translation="YNMSKAAVDQFTRSLALDLGPQGVRVNAV"/>
			</seg>
			<seg start="104176">
				<data>
CACCACGACGCTGCAGCTCGGTGATGATTACGCCGGGATTCACGGAGTTCACACGCACACCCTTGGGAGCTAGCT
CCAGAGCCACGCACCTGGTGAACTGATCCACGGCAGCCTTGGAAACATTGTATGCTAAGACTCCGGGAAAGGAAC
				</data>
				<hit pos="104216" idx="0" rc="y" pvalue="5.6e-13" match="++++++++++++++ ++++ ++++++  +" translation="VSNVRVGKPALELAVCRTFQDVAAKSVNY"/>
			</seg>
			<seg start="104626">
				<data>
CGGTCTCGTTGAGCTTATCCAAATTCCTGCCCACGATGGTGAGCAGGCCTCCCAGTTTAGCCAAGAGCACCGAAG
TACCCGCTCCAATTCCCGAACTGGCTCCGGTCACGATTATAACTTTATCCTTGAAACTGGGCATGTTGAAGTGAT
				</data>
				<hit pos="104660" idx="1" rc="y" pvalue="3.3e-09" match="+    + +++   +  +++++++++++++" translation="ITLLGGLKALLVSTGAGIGSSAGTVIIVK"/>
			</seg>
			<seg start="105451">
				<data>
CATAGGTCTCCTCGTCCATGCCGCCACGCTTGTGAATGTCAGTCACAATCACGCCGGGATTCACGGCGTTTACGC
GGACTCCTTTGGGGGCCAGTTCCAGGGCTATGCAGGCCGTGAACTGGTCCACCGCTGCCTTAGACACATTGTAGG
				</data>
				<hit pos="105512" idx="0" rc="y" pvalue="6.2e-11" match="++++++++++++++ + ++ ++++++  +" translation="VANVRVGKPALELAICATFQDVAAKSVNY"/>
			</seg>
			<seg start="105901">
				<data>
CGGCCGCCACAATGTTGTCGGCCGTCTCCTTCAGCTTCTCCTCGTTGCGACCCACGATGACCAGGAGCCCTCCGA
GTTTCGCCAAATGGACGGCGGCACTTGCTCCGATGCCGGAGCTGGCGCCGGTAACAATAATCACTTTGTCCTTGA
				</data>
				<hit pos="105956" idx="1" rc="y" pvalue="2.7e-11" match="++   + ++++ + + +++++++++++++" translation="IVLLGGLKALHVAASAGIGSSAGTVIIVK"/>
			</seg>
		</sequence>
		<sequence db="0" name="gi|7295475|gb|AE003567.1|AE003567" comment="Drosophila melanogaster genomic scaffold 142000013386050 section 54 of 54, complete sequence" length="104808">
			<score strand="both" combined_pvalue="2.03e-13" evalue="8.1e-13" frame="c"/>
			<seg start="87151">
				<data>
CCTGGAGCCAGGCAGTTGACGCGAATGCCCTCGGGCGCCAGATCCTTGGCGGCTGCCTTGGTCAAGCCAATCAGC
GCGGTCTTGCTGACGGAATAGGCTCCCAGTAGCTATGCGATTAAGATAACGGAGATAAGCATTGAACAACTGAAC
				</data>
				<hit pos="87159" idx="0" rc="y" pvalue="1.9e-14" match="+++++++++++++++++++++++ ++ ++" translation="LCNVRIGEPALDKAAAKTLGILATKSVSY"/>
			</seg>
		</sequence>
		<sequence db="0" name="gi|7289065|gb|AE002569.1|AE002569" comment="Drosophila melanogaster genomic scaffold 142000013385354, complete sequence" length="12850">
			<score strand="both" combined_pvalue="4.10e-02" evalue="0.16" frame="a"/>
		</sequence>
		<sequence db="0" name="gi|7289301|gb|AE002567.1|AE002567" comment="Drosophila melanogaster genomic scaffold 142000013385554, complete sequence" length="84373">
			<score strand="both" combined_pvalue="1.53e-01" evalue="0.61" frame="a"/>
		</sequence>
	</sequences>
	<runtime host="IMB12-009806-LT" when="Mon Sep 28 17:39:48 2015" cycles="1407638" seconds="1.408"/>
</mast>
