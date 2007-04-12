<?xml version="1.0"?>
<xsl:stylesheet version="1.0" xmlns:xsl="http://www.w3.org/1999/XSL/Transform">
<xsl:template match="@*|node()">
  <xsl:copy>
    <xsl:apply-templates select="@*|node()"/>
  </xsl:copy>
</xsl:template>
<xsl:template match="command-option[@name='bg-file']">
Read background frequencies from <i>&lt;bfile&gt;</i>. 
The default is to calculate the frequencies from the database.
If the argument is the keyword <code>motif-file</code>
the frequencies will be taken from the motif file.
</xsl:template>
</xsl:stylesheet>
