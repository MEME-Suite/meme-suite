<?xml version="1.0" encoding="ISO-8859-1"?>
<xsl:stylesheet version="1.0" 
  xmlns:xsl="http://www.w3.org/1999/XSL/Transform"
  xmlns:cis="http://zlab.bu.edu/schema/cisml"
  xmlns:fimo="http://zlab.bu.edu/schema/cisml"
>

  <xsl:output method="html" indent="yes" 
    doctype-public="-//W3C//DTD HTML 4.01 Transitional//EN"
    doctype-system="http://www.w3.org/TR/html4/loose.dtd"
  />


  <!-- Stylesheet processing starts here -->
  <xsl:template match="/fimo">
    <html>
      <xsl:call-template name="html-head"/>
      <body bgcolor='#D5F0FF'>  
        <a name="top_buttons"></a>
        <hr />
        <table summary="buttons" align="left" cellspacing="0">
          <tr>
            <td bgcolor="#00FFFF">
              <a href='#motifs'><b>Dataset and Motifs</b></a>
            </td>
            <td bgcolor="#DDFFDD">
              <a href="#sec_i"><b>High-scoring Sequences</b></a>
            </td>
            <td bgcolor="#FFDDFF">
              <a href="#sec_ii"><b>Motif Diagrams</b></a>
            </td>
            <td bgcolor="#00FF00">
              <a href="#sec_iii"><b>Annotated Sequences</b></a>
            </td>
            <td bgcolor="#DDDDFF">
              <a href="#debugging-information"><b>Debugging Information</b></a>
            </td>
          </tr>
        </table>
        <br />
        <br />
        <!-- Create the various sub-sections of the document -->
        <xsl:call-template name="version"/>
        <xsl:call-template name="database-and-motifs"/>
        <xsl:call-template name="high-scoring-sequences"/>
        <xsl:call-template name="motif-diagrams"/>
        <xsl:call-template name="debugging-information"/>
      </body>
    </html>
  </xsl:template>

  <xsl:template name="html-head">
    <!-- This template prints the HTML head block, including the document level CSS. -->
    <head>
      <meta http-equiv="Content-Type" content="text/html; charset=ISO-8859-1"/>
      <title>FIMO Results</title>
      <style type="text/css">
        td.left {text-align: left;}
        td.right {text-align: right; padding-right: 1cm;}
      </style>
    </head>
  </xsl:template>

  <xsl:template name="version">
    <!-- 
      This template prints the HTML describing the version of FIMO 
      that generated this document. 
    -->
    <hr />
    <center>
      <big><b>FIMO - Motif search tool</b></big>
    </center>
    <hr />
    <p>
      FIMO version <xsl:value-of select="@version"/>, 
      (Release date: <xsl:value-of select="@release"/>)
    </p>
    <p>
      For further information on how to interpret these results
      or to get a copy of the FIMO software please access
      <a href="http://meme.nbcr.net">http://meme.nbcr.net</a>
    </p>
  </xsl:template>

  <xsl:template name="reference">
    <!-- This template prints the instructions for citing FIMO. -->
    <hr/>
    <center>
      <a name="reference"/>
      <big><b>REFERENCE</b></big>
    </center>
    <hr/>
    <p>
    If you use this program in your research, please cite:
    </p>
    <p>
    </p>
  </xsl:template>

  <xsl:template name="model">
    <hr/>
    <center>
      <a name="model"/>
      <big><b>MODEL</b></big>
    </center>
    <hr/>
    <p>
    <img src="mhmm.png"/>
    </p>
  </xsl:template>

  <xsl:template name="database-and-motifs">
    <!-- 
      This template prints the HTML descibing the input sequences
      that were used to generate this document.
     -->
    <hr/>
    <center>
      <big>
        <b><a name="motifs">DATABASE AND MOTIFS</a></b>
      </big>
    </center>
    <hr/>
    <div style="padding-left: 0.75in; line-height: 1em; font-family: monospace;">
      <p>
        DATABASE 
        <xsl:value-of select="/fimo/settings/setting[@name='sequence file name']"/>
        <br />
        Last updated on 
        <xsl:value-of select="/fimo/settings/setting[@name='sequence file date']"/>
        <br />
        Database contains 
        <xsl:value-of select="/fimo/sequence-data/@num-sequences"/>
        sequences,
        <xsl:value-of select="/fimo/sequence-data/@num-residues"/>
        residues
      </p>
      <p>
        MOTIFS 
        <xsl:value-of select="/fimo/settings/setting[@name='MEME file name']"/>
        <xsl:text> </xsl:text>
        (<xsl:value-of select="/fimo/alphabet"/>)
        <br />
        Last updated on 
        <xsl:value-of select="/fimo/settings/setting[@name='MEME file date']"/>
        <br />
        <table>
          <thead>
          <tr>
            <td>MOTIF</td><td>WIDTH</td>
          </tr>
          </thead>
          <tbody>
          <xsl:for-each select="/fimo/motif">
            <tr>
              <td align="right"><xsl:value-of select="./@name"/></td>
              <td align="right"><xsl:value-of select="./@width"/></td>
            </tr>
          </xsl:for-each>
          </tbody>
        </table>
      </p>
      <p>
        Random model letter frequencies 
        (from <xsl:value-of select="/fimo/background/@source"/>):
        <br />
        <xsl:call-template name="bg_freq"/>
      </p>
    </div>
  </xsl:template>

  <xsl:template name="bg_freq">
    <!-- This template prints the HTML listing the background frequencies for each symbol in the alphabet. -->
    <xsl:for-each select="/fimo/background/value">
      <xsl:value-of select="./@letter"/>
      <xsl:text> </xsl:text>
      <xsl:value-of select="format-number(., '0.000')"/>
      <xsl:text> </xsl:text>
      <!-- For amino acids insert a line break very 9 characters. -->
      <xsl:variable name="letter_index" select="position()" />
      <xsl:if test="$letter_index mod 9 = 0">
        <xsl:text>&#10;</xsl:text>
      </xsl:if>
    </xsl:for-each>
  </xsl:template>

  <xsl:template match="cis:scanned-sequence">
    <!-- This template prints the individual sequences in 2 columns -->
    <tr>
      <td style="padding-right: 2em"><xsl:value-of select="@name"/></td>
      <td align="right"><xsl:value-of select="@length"/></td>
      <xsl:choose>
      <xsl:when test="count(following-sibling::*[name()=name(current())])">
        <td style="padding-left: 5em; padding-right: 2em">
          <xsl:value-of select="following-sibling::cis:scanned-sequence[1]/@name"/>
        </td>
        <td align="right">
          <xsl:value-of select="following-sibling::cis:scanned-sequence[1]/@length"/>
        </td>
        <td style="padding-left: 5em; padding-right: 2em">
          <xsl:value-of select="following-sibling::cis:scanned-sequence[2]/@name"/></td>
        <td align="right">
          <xsl:value-of select="following-sibling::cis:scanned-sequence[2]/@length"/>
        </td>
      </xsl:when>
      <xsl:otherwise>
        <td style="padding-left: 5em; padding-right: 2em"></td>
        <td align="right"></td>
      </xsl:otherwise>
      </xsl:choose>
    </tr>
  </xsl:template>

  <xsl:template match="sequence">Sequence data</xsl:template>

  <xsl:template name="debugging-information">
    <!-- This template print the HTML describing the FIMO input parameters. -->
    <hr/>
    <center>
      <a name="debugging-information"/>
      <big><b>DEBUGGING INFORMATION</b></big>
    </center>
    <hr/>
    <p>
    Command line:
    </p>
    <pre>
    <xsl:value-of select="/fimo/command-line"/>
    </pre>
    <p>
    Settings:
    </p>
    <pre>
    <table>
    <xsl:apply-templates select="/fimo/settings/setting[position() mod 3 = 1]"/>
    </table>
    </pre>
    <p>
      This information can be useful in the event you wish to report a
      problem with the FIMO software.
    </p>

  </xsl:template>

  <xsl:template match="setting">
    <!-- This template prints the individual settings in 2 columns -->
    <tr>
      <td style="padding-right: 2em"><xsl:value-of select="@name"/> = <xsl:value-of select="."/></td>
      <xsl:choose>
      <xsl:when test="count(following-sibling::*[name()=name(current())])">
        <td style="padding-left: 5em; padding-right: 2em">
          <xsl:value-of select="following-sibling::setting[1]/@name"/> = <xsl:value-of select="following-sibling::setting[1]"/>
        </td>
        <td style="padding-left: 5em; padding-right: 2em">
          <xsl:value-of select="following-sibling::setting[2]/@name"/> = <xsl:value-of select="following-sibling::setting[2]"/>
        </td>
      </xsl:when>
      <xsl:otherwise>
        <td style="padding-left: 5em; padding-right: 2em"></td>
        <td align="right"></td>
      </xsl:otherwise>
      </xsl:choose>
    </tr>
  </xsl:template>

  <xsl:template name="high-scoring-sequences">
    <!-- This template prints the matches to the pattern. -->
    <hr/>
    <center>
      <big><b>SECTION I: HIGH-SCORING SEQUENCES</b></big>
    </center>
    <table border="1">
      <thead>
        <tr>
        <td>Links</td>
        <td>Sequence Name</td>
        <td>Score</td>
        <td>Length</td>
        </tr>
      </thead>
      <tbody>
        <xsl:for-each select="document('cisml.xml')/cis:cis-element-search/cis:pattern/cis:scanned-sequence/cis:matched-element">
          <xsl:sort select="@score" order="descending"/>
          <tr>
            <td></td>
            <td align="left">
             <xsl:value-of select="../@name"/>
            </td>
            <td align="right">
             <xsl:value-of select="@score"/>
            </td>
            <td align="right">
              <xsl:value-of select="../@length"/>
            </td>
          </tr>
        </xsl:for-each>
      </tbody>
    </table>
  </xsl:template>

  <xsl:template name="motif-diagrams">
    <!-- This template prints the motif diagrams. -->
    <hr/>
    <center>
      <big><b>SECTION II: MOTIF DIAGRAMS</b></big>
    </center>
    <hr/>
    <table border="1">
      <thead>
      <tr>
        <th align="left"><br/>Name</th>
        <th align="left"><br/>Motifs</th>
        <th></th>
      </tr>
      </thead>
      <tbody>
        <xsl:for-each select="document('cisml.xml')/cis:cis-element-search/cis:pattern/cis:scanned-sequence[not (@name = preceding::cis:scanned-sequence/@name)]">
          <xsl:sort select="@name" order="ascending"/>
          <xsl:variable name="sequence_width" select="@length"/>
          <xsl:variable name="sequence_name" select="@name"/>
          <tr>
            <td><xsl:value-of select="$sequence_name"/></td>
            <td>
              <xsl:for-each select="document('cisml.xml')/cis:cis-element-search/cis:pattern/cis:scanned-sequence[@name = $sequence_name]/cis:matched-element">
                <xsl:variable name="starting">
                  <xsl:choose>
                    <xsl:when test="number(@start) &lt; number(@stop)">
                      <xsl:value-of select="@start"/>
                    </xsl:when>
                    <xsl:otherwise>
                      <xsl:value-of select="@stop"/>
                    </xsl:otherwise>
                  </xsl:choose>
                </xsl:variable>
                <xsl:variable name="ending">
                  <xsl:choose>
                    <xsl:when test="number(@start) &lt; number(@stop)">
                      <xsl:value-of select="@stop"/>
                    </xsl:when>
                    <xsl:otherwise>
                      <xsl:value-of select="@start"/>
                    </xsl:otherwise>
                  </xsl:choose>
                </xsl:variable>
                motif name 
                <xsl:value-of select="../../@name"/>
                starting=
                <xsl:value-of select="$starting"/>
                ending=
                <xsl:value-of select="$ending"/>
              </xsl:for-each>
            </td>
          </tr>
        </xsl:for-each>
        <tr>
          <td rowspan="2" style="color: blue;">SCALE</td>
          <td>
            <table>
              <tr>
                <td>
                  <xsl:call-template name="ticks">
                    <xsl:with-param name="count" select="1"/>
                    <xsl:with-param name="limit">
                      <xsl:for-each select="document('cisml.xml')/cis:cis-element-search/cis:pattern/cis:scanned-sequence/@length">
                        <xsl:sort data-type="number" order="descending"/>
                        <xsl:if test="position()=1"><xsl:value-of select="."/></xsl:if>
                      </xsl:for-each>
                    </xsl:with-param>
                  </xsl:call-template>
                </td>
              </tr>
              <tr>
                <td>
                  <xsl:call-template name="scale">
                    <xsl:with-param name="count" select="1"/>
                    <xsl:with-param name="limit">
                      <xsl:for-each select="document('cisml.xml')/cis:cis-element-search/cis:pattern/cis:scanned-sequence/@length">
                        <xsl:sort data-type="number" order="descending"/>
                        <xsl:if test="position()=1"><xsl:value-of select="."/></xsl:if>
                      </xsl:for-each>
                    </xsl:with-param>
                  </xsl:call-template>
                </td>
              </tr>
            </table>
          </td>
        </tr>
      </tbody>
    </table>
  </xsl:template>

  <xsl:template name="ticks">
      <xsl:param name="count" select="1"/>
      <xsl:param name="limit" select="1"/>
      <xsl:if test="$count &lt; $limit">
        <td style="width: 50px;" align="left"><font color="blue">|</font></td>
        <xsl:call-template name="ticks">
          <xsl:with-param name="count" select="$count + 24"/>
          <xsl:with-param name="limit" select="$limit"/>
        </xsl:call-template>
      </xsl:if>
  </xsl:template>

  <xsl:template name="scale">
      <xsl:param name="count" select="1"/>
      <xsl:param name="limit" select="1"/>
      <xsl:if test="$count &lt; $limit">
        <td style="width: 50px;" align="left"><font color="blue"><xsl:value-of select="$count"/></font></td>
        <xsl:if test="$count = 1">
          <xsl:call-template name="scale">
            <xsl:with-param name="limit" select="$limit"/>
            <xsl:with-param name="count" select="$count + 24"/>
          </xsl:call-template>
        </xsl:if>
        <xsl:if test="$count > 1">
          <xsl:call-template name="scale">
            <xsl:with-param name="limit" select="$limit"/>
            <xsl:with-param name="count" select="$count + 25"/>
          </xsl:call-template>
        </xsl:if>
      </xsl:if>
  </xsl:template>

  <xsl:template name="cis:matched-element">
  <tr>
  <td>
   <xsl:value-of select="@start"/>
  </td>
  <td>
   <xsl:value-of select="@start"/>
  </td>
  <td>
   <xsl:value-of select="@stop"/>
  </td>
  <td>
   <xsl:value-of select="@score"/>
  </td>
  </tr>
  </xsl:template>

  <xsl:template name="alphabet">
    <!-- This template concatenates the symbols of the alphabet into a single string. -->
    <xsl:for-each select="/MEME/training_set/alphabet/letter">
      <xsl:value-of select="@symbol"/>
    </xsl:for-each>
  </xsl:template>

  <xsl:template match="site">
    <!-- This template prints the HTML for color-coded alphabet symbols for a motif site. -->
    <xsl:for-each select="./letter_ref">
      <xsl:call-template name="letter_ref"/>
    </xsl:for-each>
  </xsl:template>

  <xsl:template name="letter_ref">
    <!-- This template prints the HTML for a color-coded symbol alphabet symbold. -->
    <xsl:choose> 
      <xsl:when test="/MEME/training_set/alphabet/@id='amino-acid'">
        <!-- Amino Acid Alphabet -->
        <xsl:call-template name="amino_acid">
          <xsl:with-param name="residue"><xsl:value-of select="id(@letter_id)/@symbol"/></xsl:with-param>
        </xsl:call-template>
      </xsl:when>
      <xsl:otherwise>
        <!-- DNA Alphabet -->
        <xsl:call-template name="nucleotide">
          <xsl:with-param name="residue"><xsl:value-of select="id(@letter_id)/@symbol"/></xsl:with-param>
        </xsl:call-template>
      </xsl:otherwise>
    </xsl:choose>
  </xsl:template>

  <xsl:template name="amino_acid">
    <!-- This template prints a color coded amino acid symbol. -->
    <xsl:param name="residue"/>
    <xsl:variable name="color">
      <xsl:choose> 
        <xsl:when test="$residue='A'">blue</xsl:when>
        <xsl:when test="$residue='C'">blue</xsl:when>
        <xsl:when test="$residue='F'">blue</xsl:when>
        <xsl:when test="$residue='I'">blue</xsl:when>
        <xsl:when test="$residue='L'">blue</xsl:when>
        <xsl:when test="$residue='V'">blue</xsl:when>
        <xsl:when test="$residue='W'">blue</xsl:when>
        <xsl:when test="$residue='M'">blue</xsl:when>
        <xsl:when test="$residue='N'">green</xsl:when>
        <xsl:when test="$residue='Q'">green</xsl:when>
        <xsl:when test="$residue='S'">green</xsl:when>
        <xsl:when test="$residue='T'">green</xsl:when>
        <xsl:when test="$residue='D'">magenta</xsl:when>
        <xsl:when test="$residue='E'">magenta</xsl:when>
        <xsl:when test="$residue='K'">red</xsl:when>
        <xsl:when test="$residue='R'">red</xsl:when>
        <xsl:when test="$residue='H'">pink</xsl:when>
        <xsl:when test="$residue='G'">orange</xsl:when>
        <xsl:when test="$residue='P'">yellow</xsl:when>
        <xsl:when test="$residue='Y'">turquoise</xsl:when>
        <xsl:otherwise>black</xsl:otherwise>
      </xsl:choose> 
    </xsl:variable>
    <font color="{$color}"><xsl:value-of select="$residue"/></font>
  </xsl:template>

  <xsl:template name="nucleotide">
    <!-- This template prints a color coded nucleotide symbol.-->
    <xsl:param name="residue"/>
    <xsl:variable name="color">
      <xsl:choose> 
        <xsl:when test="$residue='A'">red</xsl:when>
        <xsl:when test="$residue='C'">blue</xsl:when>
        <xsl:when test="$residue='G'">orange</xsl:when>
        <xsl:when test="$residue='T'">green</xsl:when>
        <xsl:otherwise>black</xsl:otherwise>
      </xsl:choose> 
    </xsl:variable>
    <font color="{$color}"><xsl:value-of select="$residue"/></font>
  </xsl:template>

  <xsl:template name="explanation">
    <!-- This template prints the boilerplate HTML describinb the MEME output document -->
    <a name="explanation"/>
    <center>
      <hr/>
      <h3>
        EXPLANATION OF FIMO RESULTS
      </h3>
      <hr/>
    </center>
  </xsl:template>

  <xsl:template name="pick_color">
    <xsl:param name="index" select="1"/>
    <xsl:choose>
      <xsl:when test="($index mod 16) = 1">aqua</xsl:when>
      <xsl:when test="($index mod 16) = 2">blue</xsl:when>
      <xsl:when test="($index mod 16) = 3">red</xsl:when>
      <xsl:when test="($index mod 16) = 4">fuchsia</xsl:when>
      <xsl:when test="($index mod 16) = 5">yellow</xsl:when>
      <xsl:when test="($index mod 16) = 6">lime</xsl:when>
      <xsl:when test="($index mod 16) = 7">teal</xsl:when>
      <xsl:when test="($index mod 16) = 8">#444444</xsl:when>
      <xsl:when test="($index mod 16) = 9">green</xsl:when>
      <xsl:when test="($index mod 16) = 10">silver</xsl:when>
      <xsl:when test="($index mod 16) = 11">purple</xsl:when>
      <xsl:when test="($index mod 16) = 12">olive</xsl:when>
      <xsl:when test="($index mod 16) = 13">navy</xsl:when>
      <xsl:when test="($index mod 16) = 14">maroon</xsl:when>
      <xsl:when test="($index mod 16) = 15">black</xsl:when>
      <xsl:when test="($index mod 16) = 0">white</xsl:when>
    </xsl:choose>
  </xsl:template>

  <xsl:template name="pick_font_color">
    <xsl:param name="index" select="1"/>
    <xsl:choose>
      <xsl:when test="($index mod 16) = 1">black</xsl:when>
      <xsl:when test="($index mod 16) = 2">white</xsl:when>
      <xsl:when test="($index mod 16) = 3">black</xsl:when>
      <xsl:when test="($index mod 16) = 4">black</xsl:when>
      <xsl:when test="($index mod 16) = 5">black</xsl:when>
      <xsl:when test="($index mod 16) = 6">black</xsl:when>
      <xsl:when test="($index mod 16) = 7">white</xsl:when>
      <xsl:when test="($index mod 16) = 8">white</xsl:when>
      <xsl:when test="($index mod 16) = 9">black</xsl:when>
      <xsl:when test="($index mod 16) = 10">black</xsl:when>
      <xsl:when test="($index mod 16) = 11">white</xsl:when>
      <xsl:when test="($index mod 16) = 12">white</xsl:when>
      <xsl:when test="($index mod 16) = 13">white</xsl:when>
      <xsl:when test="($index mod 16) = 14">white</xsl:when>
      <xsl:when test="($index mod 16) = 15">white</xsl:when>
      <xsl:when test="($index mod 16) = 0">black</xsl:when>
    </xsl:choose>
  </xsl:template>

  <xsl:template name="contributing_site_table">
    <!-- This template print out the table of contributing sites for a motif -->
    <xsl:param name="motif_width"/>
    <xsl:variable name="motif_index" select="position()" />
    <table cellpadding="0.5cm">
      <thead>
      <tr>
        <th align="left" style="padding-right: 1cm">NAME
         <a name="sites{$motif_index}"/>
         </th>
         <xsl:if test="/MEME/model/strands='both'">
          <th align="left" style="padding-right: 1cm">STRAND</th>
        </xsl:if>
        <th align="left" style="padding-right: 1cm">START</th>
        <th align="left" style="padding-right: 2cm">P-VALUE</th>
        <th align="center"><a href="#sites_doc">SITES</a></th>
      </tr>
      </thead>
      <tbody>
        <xsl:for-each select="contributing_sites/contributing_site">
          <xsl:sort select="@pvalue" data-type="number"/>
          <xsl:variable name="sequence_id" select="@sequence_id" />
          <tr>
            <td>
              <xsl:value-of select="/MEME/training_set/sequence[@id=$sequence_id]/@name"/>
            </td>
            <xsl:if test="/MEME/model/strands='both'">
              <td align="center" style="padding-right: 1cm"><xsl:if test="@strand='plus'">+</xsl:if><xsl:if test="@strand='minus'">-</xsl:if></td>
            </xsl:if>
            <td align="right" style="padding-right: 1cm"><xsl:value-of select="@position"/></td>
            <td align="right" style="padding-right: 2cm"><xsl:value-of select="@pvalue"/></td>
            <td align="right" style="padding-right: 2mm"><tt><big><font color="grey"><xsl:value-of select="left_flank"/></font></big></tt></td>
            <td><tt><big><b>
              <xsl:apply-templates select="site"/>
            </b></big></tt></td>
            <td align="left" style="padding-left: 2mm"><tt><big><font color="grey"><xsl:value-of select="right_flank"/></font></big></tt></td>
          </tr>
        </xsl:for-each>
      </tbody>
    </table>
  </xsl:template>


</xsl:stylesheet>
