<?xml version="1.0"?>
<!-- This stylesheet inserts common scripts, CSS styleseets, opening titles
     and footers into HTML documents -->
<xsl:stylesheet version="1.0" xmlns:xsl="http://www.w3.org/1999/XSL/Transform"
                
>
  <xsl:output method="xml"
              doctype-public="-//W3C//DTD XHTML 1.0 Transitional//EN"
              doctype-system="http://www.w3.org/TR/xhtml1/DTD/xhtml1-transtional.dtd" 
              encoding="UTF-8" 
  />

  <xsl:template match="/">
    <xsl:apply-templates />
  </xsl:template>

  <xsl:template match="node()|@*">
    <xsl:copy>
      <xsl:apply-templates select="node()|@*"/>
    </xsl:copy>
  </xsl:template>

  <xsl:template match="head">
      <!-- Recreate the head element with all its attributes -->
      <xsl:element name="head">
        <xsl:for-each select="@*">
          <xsl:attribute name="{name()}"><xsl:value-of select="." /></xsl:attribute>
        </xsl:for-each>
        <!-- Copy all existing elements in head to output. -->
        <xsl:apply-templates />
        <!-- Include standard stylesheets in head. -->
        <link href="./meme-suite.css" rel="stylesheet" type="text/css"/>
      </xsl:element>
  </xsl:template>

  <xsl:template match="body">
    <!-- Recreate the body element with all its attributes -->
    <xsl:element name="body">
      <xsl:for-each select="@*">
        <xsl:attribute name="{name()}"><xsl:value-of select="." /></xsl:attribute>
      </xsl:for-each>
      <!-- Two column layout with menu in left column. -->
      <table class="maintable">
        <tr>
          <!-- Script creates menu elements -->
          <script src="meme-suite.js" type="text/javascript"/>
          <!-- Content goes in this column -->
          <td class="maintablewidth">
            <div id="main">
              <!-- Insert standard top of page heading. -->
              <table style="padding: 0; font-family: sans-serif; font-weight: bold; margin-bottom: 22px;">
                <tr>
                  <td style="padding-left: 0; padding-right: 0; padding-top: 0; padding-bottom: 0;
                  margin-top: 0; margin-bottom: 0; font-size: 36px; color: #008F8F; ">The MEME Suite</td>
                </tr>
                <tr style="border-bottom-color: #008F8F; border-bottom-style: double;">
                  <td style="padding-left: 0; padding-right: 0; padding-top: 0; margin-top: 0; font-size: 22px;">Motif-based sequence analysis tools</td>
                </tr>
              </table>
              <!-- Copy all existing elements in body to output. -->
              <xsl:apply-templates />
              <!-- Append standard footer -->
              <table style="text-align: center;" width="100%">
                <tr>
                  <td style="text-align: left;"><b>Version @VERSION@</b></td>
                  <td style="text-align: right;"><b>Powered by <a href="http://nbcr.net/services/opal/">Opal</a></b></td>
                </tr>
              </table>
              <hr/>
              <table align="center">
                <tr style="text-align: center;">
                  <td><a href="intro.html">Home</a></td>
                  <td><a href="submit.html">Submit a Job</a></td>
                  <td><a href="documentation.html">Documentation</a></td>
                  <td><a href="downloads.html">Downloads</a></td>
                  <td><a href="resources.html">Resources</a></td>
                  <td><a href="alternates.html">Alternate Servers</a></td>
                  <td><a href="authors.html">Authors</a></td>
                  <td><a href="cite.html">Citing</a></td>
                </tr>
              </table>
            </div>
          </td>
        </tr>
      </table>
    </xsl:element>
  </xsl:template>

</xsl:stylesheet>
