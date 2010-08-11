<?xml version="1.0"?>
<xsl:stylesheet version="1.0"
 xmlns:xsl="http://www.w3.org/1999/XSL/Transform"
 xmlns:cis="http://zlab.bu.edu/schema/cisml"
 xmlns:mem="http://noble.gs.washington.edu/meme"
>
  <xsl:output method="text" />

  <!-- A stylesheet to create a GFF formated file from CisML.-->

  <xsl:template match="/*">
    <xsl:text>track type=wiggle_0 name="plasmo" description="FIMO scan of plasmo"</xsl:text>
    <xsl:text>&#10;</xsl:text>
    <xsl:apply-templates select="cis:pattern/cis:scanned-sequence/cis:matched-element">
      <xsl:sort order="ascending" data-type="text" select="../@name"/>
      <xsl:sort order="ascending" data-type="text" select="../../@name"/>
    </xsl:apply-templates>
  </xsl:template>

  <xsl:template match="cis:matched-element">
   <xsl:text>variablestep </xsl:text>
   <xsl:text>chrom=</xsl:text>
   <xsl:value-of select="../@name"/>
   <xsl:text> span=</xsl:text>
   <xsl:choose>
     <xsl:when test="@start &lt; @stop">
       <xsl:value-of select="@stop - @start"/>
       <xsl:text>&#10;</xsl:text>
       <xsl:value-of select="@start"/>
       <xsl:text>&#9;</xsl:text>
       <xsl:value-of select="@score"/>
       <xsl:text>&#10;</xsl:text>
     </xsl:when>
     <xsl:otherwise>
       <xsl:value-of select="@start - @stop"/>
       <xsl:text>&#10;</xsl:text>
       <xsl:value-of select="@stop"/>
       <xsl:text>&#9;</xsl:text>
       <xsl:value-of select="@score"/>
       <xsl:text>&#10;</xsl:text>
     </xsl:otherwise>
   </xsl:choose>
  </xsl:template>

</xsl:stylesheet>
