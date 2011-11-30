/*
 * FILE: html-monolith.h
 * AUTHOR: James Johnson 
 * CREATE DATE: 30-November-2011
 * PROJECT: shared
 * COPYRIGHT: UQ, 2011
 * VERSION: $Revision: 1.0 $
 * DESCRIPTION: It's easier for the user to handle one html results file than 
 * a html file, a couple of javascript files and a couple of css files. However 
 * when developing it is easier to keep the files seperate. This provides the
 * tools to merge all the disparate resources into one file as well as easily
 * generate JSON data to subsitiute for an included script file at run time.
 */

typedef struct monolith_writer MLWR_T;

/*
 * mlwr_create
 * Creates a html monolith writer.
 * Takes the directory to search for sources, the name of the primary source.
 * Returns null if the primary source does not exist.
 */
MLWR_T* mlwr_create(char* search_dir, char* primary_source);

/*
 * mlwr_destroy
 * Destroys a html monolith writer.
 */
void mlwr_destroy(MLWR_T* mlwr);

/*
 * mlwr_set_dest_name
 * Sets the output directory and file name.
 */
void mlwr_set_dest_name(MLWR_T* mlwr, char* directory, char* name);

/*
 * mlwr_set_dest_path
 * Sets the full path to the output file.
 */
void mlwr_set_dest_path(MLWR_T* mlwr, char* path);

/*
 * mlwr_set_dest_file
 * Sets the output file and if it should be closed automatically.
 */
void mlwr_set_dest_file(MLWR_T* mlwr, FILE *file, int close);

/*
 * mlwr_replace_json
 * Tell the html monolith writer to stop when it encounters the replaced script
 * and let the user write a Javascript Object Notation variable in its place.
 */
void mlwr_replace_json(MLWR_T* mlwr, char* replaced_script, char* variable_name);

/*
 * mlwr_output
 * Writes until encountering the next script to be replaced with JSON or the end
 * of the primary source. Returns the variable name if doing a JSON replacement 
 * or NULL on EOF.
 */
char* mlwr_output(MLWR_T* mlwr);

/*
 * mlwr_json_writer
 * Returns the JSON writer for the current JSON replaced script.
 */
JSONWR_T* mlwr_json_writer(MLWR_T* mlwr);
