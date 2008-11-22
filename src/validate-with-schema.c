#include <stdio.h>
#include <string.h>
#include <libxml/parser.h>
#include <libxml/xmlschemas.h>

int main(int argc, char *argv[]) {

  if (argc != 3) {
    printf("Usage: validate_cisml <Schema file> <XML file>\n");
    exit(0);
  }

  const char *schema_filename = argv[1];
  const char *cisml_filename = argv[2];

  // Load and parse the XML file.
  xmlParserCtxtPtr ctxt = xmlNewParserCtxt();
  if (ctxt == NULL) {
    printf("Failed to create XML parser.\n");
    exit(1);
  }
  xmlDocPtr cisml_doc = xmlCtxtReadFile(
    ctxt, 
    cisml_filename,
    NULL,  // encoding
    XML_PARSE_RECOVER | XML_PARSE_NOERROR | XML_PARSE_NOWARNING // parse options
  );

  // Did the XML file parse?
  if (cisml_doc == NULL || ctxt->valid == 0) {
    fprintf(stderr, "File %s is not a valid XML file.\n", cisml_filename);
    xmlFreeParserCtxt(ctxt);
    exit(1);
  }

  // Load and parse the schema
  xmlSchemaParserCtxtPtr schema_ctxt = xmlSchemaNewParserCtxt(schema_filename);
  if (!schema_ctxt) {
    printf("Failed to create Schema parser context.\n");
    xmlFreeDoc(cisml_doc);
    xmlFreeParserCtxt(ctxt);
    exit(1);
  }
  xmlSchemaPtr schema_ptr = xmlSchemaParse(schema_ctxt);
  if (!schema_ptr) {
    printf("Failed to parse schema.\n");
    xmlSchemaFreeParserCtxt(schema_ctxt);
    xmlFreeDoc(cisml_doc);
    xmlFreeParserCtxt(ctxt);
    exit(1);
  }

  // Validate the XML doc with the schema
  xmlSchemaValidCtxtPtr schema_valid_ctxt = xmlSchemaNewValidCtxt(schema_ptr);
  if (!schema_valid_ctxt) {
    printf("Failed to create schema validation context.\n");
    xmlSchemaFree(schema_ptr);
    xmlSchemaFreeParserCtxt(schema_ctxt);
    xmlFreeDoc(cisml_doc);
    xmlFreeParserCtxt(ctxt);
    exit(1);
  }
  int is_not_valid = xmlSchemaValidateDoc(schema_valid_ctxt, cisml_doc);

  // Did doc validate with the schema?
  if (is_not_valid) {
    fprintf(
      stderr, 
      "File %s is not a valid instance of the schema in %s.\n", 
      cisml_filename,
      schema_filename
    );
  }
  else {
    fprintf(
      stderr, 
      "File %s is a valid instance of the schema in %s.\n", 
      cisml_filename,
      schema_filename
    );
  }

  // Cleanup
  xmlSchemaFreeValidCtxt(schema_valid_ctxt);
  xmlSchemaFree(schema_ptr);
  xmlSchemaFreeParserCtxt(schema_ctxt);
  xmlFreeDoc(cisml_doc);
  xmlFreeParserCtxt(ctxt);
  xmlCleanupParser();

  return is_not_valid ? 1 : 0;

}
