/*
 * Three types of URLS
 * 1) Relative URLs -
 *      Displayed all the time. These will have the path prefix appended. This
 *      type of URL is the default.
 * 2) Webserver URLs - 
 *      Only displayed when running on a webserver or if a webserver URL has
 *      been provided. When running on a webserver these should behave like
 *      relative URLs and have the path prefix appended, otherwise they should
 *      have the full server_url appended.
 * 3) Absolute URLs -
 *      Displayed all the time. These always go to the same site.
 *
 */


menu_data = {
  "header": {
    "title": "MEME Suite @VERSION@",
    "doc_url": "doc/overview.html",
    "web_url": "intro.html"
  },
  "topics": [
    {
      "title": "Motif Discovery",
      "info": "Discover motifs.",
      "server": true,
      "topics": [
        {
          "title": "MEME",
          "info": "Discover new motifs with MEME. MEME supports unaligned DNA, RNA and protein datasets.",
          "url": "cgi-bin/meme.cgi",
          "server": true
        }, {
          "title": "DREME",
          "info": "Discover new motifs with DREME. DREME supports unaligned DNA and RNA datasets.",
          "url": "cgi-bin/dreme.cgi",
          "server": true
        }, {
          "title": "MEME-ChIP",
          "info": "Discover motifs in large datasets approximately centered on a feature of interest (eg. ChIP-seq peaks). MEME-ChIP supports unaligned DNA and RNA datasets but prefers all sequences to have the same length (around 500bp).",
          "url": "cgi-bin/meme-chip.cgi",
          "server": true
        }, {
          "title": "GLAM2",
          "info": "Discover gapped motifs with GLAM2. GLAM2 supports unaligned DNA and protein datasets.",
          "url": "cgi-bin/glam2.cgi",
          "server": true
        }
      ]
    }, {
      "title": "Motif Enrichment",
      "info": "Find enriched motifs.",
      "server": true,
      "topics": [
         /*
        {
          "title": "AME",
          "info": "Find DNA motifs which are enriched in the input sequences.",
          "url": "cgi-bin/ame.cgi",
          "server": true
        },*/
        {
          "title": "CentriMo",
          "info": "Find DNA motifs which have a local enrichment in the input sequences.",
          "url": "cgi-bin/centrimo.cgi",
          "server": true
        }, {
          "title": "SpaMo",
          "info": "Find known motifs that occur with preferred spacings relative to a primary motif in a set of DNA sequences.",
          "url": "cgi-bin/spamo.cgi",
          "server": true
        }, {
          "title": "GOMo",
          "info": "Identify possible roles (Gene Ontology terms) for DNA binding motifs.",
          "url": "cgi-bin/gomo.cgi",
          "server": true
        }
      ]
    }, {
      "title": "Motif Scanning",
      "info": "Find motif binding sites.",
      "server": true,
      "topics": [
        {
          "title": "FIMO",
          "info": "Search for motif sites in DNA, RNA or protein sequences.",
          "url": "cgi-bin/fimo.cgi",
          "server": true
        }, {
          "title": "MAST",
          "info": "Search for motif sites and order by best combined match in the output in DNA, RNA or protein sequences.",
          "url": "cgi-bin/mast.cgi",
          "server": true
        }, {
          "title": "MCAST",
          "info": "Search for clusters of motifs in DNA or RNA sequences.",
          "url": "cgi-bin/mcast.cgi",
          "server": true
        }, {
          "title": "GLAM2Scan",
          "info": "Search for GLAM2 motifs in DNA or protein sequences.",
          "url": "cgi-bin/glam2scan.cgi",
          "server": true
        }
      ]
    }, {
      "title": "Motif Comparison",
      "info": "Compare motifs.",
      "server": true,
      "topics": [
        {
          "title": "Tomtom",
          "info": "Compare DNA motifs to existing DNA motif databases.",
          "url": "cgi-bin/tomtom.cgi",
          "server": true
        }
      ]
    }, {
      "title": "Guides & Tutorials",
      "info": "Find out how to use the MEME Suite.",
      "topics": [
        {
          "title": "Analyse ChIP-seq results"
        }, {
          "title": "Scan a genome"
        }
      ]
    }, {
      "title": "Sample Outputs",
      "info": "See sample outputs for MEME Suite programs.",
      "topics": [
        {
          "divider": true,
          "title": "Motif Discovery",
        }, {
          "title": "MEME Sample",
          "info": "See sample output for MEME.",
          "url": "doc/examples/meme_example_output_files/meme.html"
        }, {
          "title": "DREME Sample",
          "info": "See sample output for DREME.",
          "url": "doc/examples/dreme_example_output_files/dreme.html"
        }, {
          "title": "MEME-ChIP Sample",
          "info": "See sample output for MEME-ChIP.",
          "url": "doc/examples/memechip_example_output_files/index.html"
        }, {
          "title": "GLAM2 Sample",
          "info": "See sample output for GLAM2.",
          "url": "doc/examples/glam2_example_output_files/glam2.html"
        }, {
          "divider": true,
          "title": "Motif Enrichment"
        },/* {
          "title": "AME",
          "info": "See sample output for AME.",
          "url": "doc/examples/ame_example_output_files/ame.html"
        },*/ {
          "title": "CentriMo Sample",
          "info": "See sample output for CentriMo.",
          "url": "doc/examples/centrimo_example_output_files/centrimo.html"
        }, {
          "title": "SpaMo Sample",
          "info": "See sample output for SpaMo",
          "url": "doc/examples/spamo_example_output_files/spamo.html"
        },/* {
          "title": "GOMo",
          "info": "See sample output for GOMo.",
          "url": "doc/examples/gomo_example_output_files/gomo.html"
        },*/ {
          "divider": true,
          "title": "Motif Scanning"
        }, {
          "title": "FIMO Sample",
          "info": "See sample output for FIMO.",
          "url": "doc/examples/fimo_example_output_files/fimo.html"
        }, {
          "title": "MAST Sample",
          "info": "See sample output for MAST.",
          "url": "doc/examples/mast_example_output_files/mast.html"
        }, {
          "title": "MCAST Sample",
          "info": "See sample output files for MCAST.",
          "url": "doc/examples/mcast_example_output_files/mcast.html"
        }, {
          "title": "GLAM2Scan Sample",
          "info": "See sample output files for GLAM2Scan.",
          "url": "doc/examples/glam2scan_example_output_files/glam2scan.html"
        }, {
          "divider": true,
          "title": "Motif Comparison"
        }, {
          "title": "Tomtom Sample",
          "info": "See sample output files for Tomtom.  ",
          "url": "doc/examples/tomtom_example_output_files/tomtom.html"
        }
      ]
    }, {
      "title": "File Format Reference",
      "info": "Read about the file formats that the MEME Suite uses.",
      "topics": [
        {
          "title": "FASTA Sequence",
          "info": "FASTA sequence format is the main sequence format read by tools in the MEME Suite.",
          "url": "doc/fasta-format.html"
        }, {
          "title": "MEME Motif",
          "info": "MEME motif format is the main motif format read by tools in the MEME Suite.",
          "url": "doc/meme-format.html"
        }, {
          "title": "Markov Background Model",
          "info": "Background letter frequencies can be specified to MEME Suite tools using this Markov model based format.",
          "url": "doc/bfile-format.html"
        }, {
          "title": "Rarer Used Formats",
          "info": "See the complete list of formats that are documented in the MEME Suite.",
          "url": "doc/overview.html#formats"
        }
      ]
    }, {
      "title": "Command-line Reference",
      "info": "Read about using the MEME Suite on the command line.",
      "local": true,
      "topics": [ 
        {
          "title": "Overview",
          "info": "See an overview listing of all the tools in the MEME Suite.",
          "url": "doc/overview.html"
        }, {
          "divider": true,
          "title": "Motif Discovery",
        }, {
          "title": "MEME",
          "info": "Read documentation on running MEME from the command-line.",
          "url": "doc/meme.html"
        }, {
          "title": "DREME",
          "info": "Read documentation on running DREME from the command-line.",
          "url": "doc/dreme.html"
        }, {
          "title": "MEME-ChIP",
          "info": "Read documentation on running MEME-ChIP from the command-line.",
          "url": "doc/meme-chip.html"
        }, {
          "title": "GLAM2",
          "info": "Read documentation on running GLAM2 from the command-line.",
          "url": "doc/glam2.html"
        }, {
          "divider": true,
          "title": "Motif Enrichment"
        }, {
          "title": "AME",
          "info": "Read documentation on running AME from the command-line.",
          "url": "doc/ame.html"
        }, {
          "title": "CentriMo",
          "info": "Read documentation on running CentriMo from the command-line.",
          "url": "doc/centrimo.html"
        }, {
          "title": "SpaMo",
          "info": "Read documentation on running SpaMo from the command-line.",
          "url": "doc/spamo.html"
        }, {
          "title": "GOMo",
          "info": "Read documentation on running GOMo from the command-line.",
          "url": "doc/gomo.html"
        }, {
          "divider": true,
          "title": "Motif Scanning"
        }, {
          "title": "FIMO",
          "info": "Read documentation on running FIMO from the command-line.",
          "url": "doc/fimo.html"
        }, {
          "title": "MAST",
          "info": "Read documentation on running MAST from the command-line.",
          "url": "doc/mast.html"
        }, {
          "title": "MCAST",
          "info": "Read documentation on running MCAST from the command-line.",
          "url": "doc/mcast.html"
        }, {
          "title": "GLAM2Scan",
          "info": "Read documentation on running GLAM2Scan from the command-line.",
          "url": "doc/glam2scan.html"
        }, {
          "divider": true,
          "title": "Motif Comparison"
        }, {
          "title": "Tomtom",
          "info": "Read documentation on running Tomtom from the command-line.",
          "url": "doc/tomtom.html"
        }
      ]
    }, {
      "title": "Download & Install",
      "info": "Download a copy of the MEME Suite for local installation.",
      "topics": [
        /*
        {
          "title": "Download Latest Source Release",
          "info": "Download the most recently released version of the MEME Suite.",
          "url": "http://meme.nbcr.net/downloads/meme_current.html",
          "target": "_hidden",
          "absolute": true
        }, {
          "title": "Download Patches for Latest Release",
          "info": "Patches are used to fix problems discovered with a release. You should install all patches as part of the installation process.",
          "url": "patches.html"
        }, {
          "title": "Download Latest Motif Databases",
          "info": "Download motif databases for use with Tomtom, CentriMo, MEME-ChIP, etc.",
          "url": "http://meme.nbcr.net/downloads/databases/motif_databases_current.html",
          "target": "_hidden",
          "absolute": true
        }, {
          "title": "Download Latest GOMo Databases",
          "info": "Download databases for use with GOMo.",
          "url": "http://meme.nbcr.net/downloads/databases/gomo_databases_current.html",
          "target": "_hidden",
          "absolute": true
        }, */
        {
          "title": "Download MEME Suite Releases",
          "info": "Download a copy of the MEME Suite for local installation, as well as motif databases and GOMO databases which can be used with it.",
          "url": "ftp://ftp.ebi.edu.au/pub/software/MEME/",
          "absolute": true
        }, {
          "title": "Installation Guide",
          "info": "Learn how to install the MEME Suite.",
          "url": "doc/meme-install.html"
        }, {
          "title": "Command-line Reference",
          "info": "Access an overview for using the command-line tools.",
          "server": true,
          "url": "doc/overview.html"
        }, {
          "title": "Release Notes",
          "info": "Find out what was added to the MEME Suite in this and previous releases.",
          "url": "doc/release-notes.html"
        }, {
          "title": "Release Announcement Group",
          "info": "Join this google group to be notified of new MEME Suite releases and patches.",
          "url": "https://groups.google.com/forum/#!forum/meme-suite-releases",
          "absolute": true
        }, {
          "title": "Copyright Notice",
          "info": "Read the copyright notice.",
          "url": "doc/copyright.html"
        }, {
          "title": "Commerical Licensing [PDF]",
          "info": "Acquire a licence for commercial use.",
          "url": "http://invent.ucsd.edu/technology/cases/2010/documents/MEME4_0_Jun_28_2011.pdf",
          "absolute": true
        }
      ]
    }, {
      "title": "Help",
      "info": "Ask support questions.",
      "topics": [
        {
          "title": "Frequently Asked Questions",
          "info": "A list of frequently asked questions and their answers.",
          "url": "doc/general-faq.html"
        }, {
          "title": "Q&A Forum",
          "info": "Ask questions on the forums.",
          "url": "https://groups.google.com/forum/#!forum/meme-suite",
          "absolute": true
        }, {
          "title": "Email Site Contact",
          "info": "Send the site owner an email. This link will open your email client",
          "url": "mailto:@CONTACT@",
          "show_test": function(is_server, subs) {return subs["CONTACT"] !== ""},
          "absolute": true
        }, {
          "title": "Email Developers",
          "info": "Send the developers an email. This link will open your email client",
          "url": "mailto:@DEV_CONTACT@",
          "absolute": true
        }
      ]
    }, {
      "title": "Alternate Servers",
      "info": "List of other places that run the MEME Suite.",
      "topics": [
        {
          "title": "NBCR",
          "info": "The main MEME Site site.",
          "url": "http://meme.nbcr.net",
          "absolute": true
        },
        {
          "title": "EBI (Australia)",
          "url": "http://meme.ebi.edu.au",
          "absolute": true
        },
        {
          "title": "GenQuest",
          "url": "http://tools.genouest.org/tools/meme/",
          "absolute": true
        }
      ]
    }, {
      "title": "Authors & Citing",
      "info": "Find out who contributed to the MEME Suite.",
      "topics": [
        {
          "title": "Authors",
          "info": "The authors of the MEME Suite.",
          "url": "doc/authors.html"
        }, {
          "title": "Citing the MEME Suite",
          "info": "How to cite the MEME Suite or individual tools from the MEME Suite.",
          "url": "doc/cite.html"
        }
      ]
    }
  ],
  "opal_site": "http://opal.nbcr.net/"
};
menu_data_loaded = true;
menu_script_loaded();
