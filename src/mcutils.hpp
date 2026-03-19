/* General purpose routines */

#ifndef MCUTILS_HPP
#define MCUTILS_HPP

#include <dirent.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>

#define LMAX 10000 /* Initial capacity for Charlist dynamic arrays (number of elements).
                    * Chosen to comfortably exceed the largest expected directory listing
                    * (number of .mps files) or file line count without reallocation.
                    * Note: realloc_charlist() contains a pointer/size_t casting bug and
                    * must not be relied upon; LMAX is sized to avoid it in practice. */

/**
 * Return the file extension of a file specification string.
 *
 * The returned string is a pointer to the last occurrence of '.'
 * in the string, or an empty string if the '.' is not found.
 *
 * @param fspec The file specification string
 *
 * @return The file extension string, or an empty string.
 */
inline const char *
get_file_extension(const char *fspec)
{
    const char *e = strrchr (fspec, '.');
    if (e == nullptr)
        e = "";
    return ++e; /* pointer increased to avoid "." in extension */
}

/**
 * Return a copy of the string with the file extension removed.
 *
 * If the string does not have a file extension, the returned string is a copy of the original.
 *
 * @param mystr The string to remove the extension from.
 *
 * @return A dynamically allocated string with the extension removed.
 */
inline char *
remove_file_extension(char* mystr)
{
    char *retstr;
    char *lastdot;
    if (mystr == nullptr)
         return nullptr;
    if ((retstr = static_cast<char*>(malloc (strlen (mystr) + 1))) == nullptr)
        return nullptr;
    strcpy (retstr, mystr);
    lastdot = strrchr (retstr, '.');
    if (lastdot != nullptr)
        *lastdot = '\0';
    return retstr;
}

/**
 * Check if the file_name has the given extension.
 *
 * @param file_name The file name to check
 * @param extension The extension to check for
 *
 * @return 1 if the file has the given extension, 0 otherwise
 */
inline int
is_extension(const char *file_name, const char *extension)
{
    if(strcmp(get_file_extension(file_name), extension) == 0)
        return 1;
    return 0;
}

/* Concatenate parent_path and file_path into full_path (i.e., full_path = parent_path + file_path).
 * full_path must be pre-allocated with capacity >= strlen(parent_path) + strlen(file_path) + 1.
 * No path separator is inserted; parent_path should already end with '/' when building
 * a directory + filename path. */
inline void
set_full_path(char *full_path, const char *parent_path, const char *file_path)
{
    	    strcpy(full_path, parent_path);
    	    strcat(full_path, file_path);
}

/* A dynamic array of char* to get file or directory contents*/
typedef struct {
	char **array;
	size_t n;
} Charlist;

inline void
alloc_charlist(Charlist *charlist)
{
if (!(charlist->array = static_cast<char**>(calloc (LMAX, sizeof *charlist->array )))) {
	fprintf (stderr, "error: memory allocation failed.");
	exit(-1);
}
}

inline size_t
realloc_charlist(Charlist *charlist, size_t *p_lmax)
{
	size_t lmax = reinterpret_cast<size_t>(p_lmax);
        if (charlist->n == lmax) {      /* if lmax lines reached, realloc   */
            char **tmp = static_cast<char**>(realloc (charlist->array, lmax * 2 * sizeof *charlist->array));
            if (!tmp)
		exit(-1);
            charlist->array = tmp;
            return lmax * 2;
        }
	return lmax;
}

inline void free_charlist(Charlist c)
{
    	for (int i = 0; i < static_cast<int>(c.n); i++)
        	free (c.array[i]);
    	free (c.array);
}

/* Read each file name of a directory*/
inline Charlist
read_dir(const char *dir_path)
{
	Charlist charlist = {nullptr, 0};
    	size_t lmax = LMAX;         /* current array pointer allocation */
    	DIR *d;
    	struct dirent *dir;

    	d = opendir(dir_path);
    	if (!d) {
        	fprintf (stderr, "error: opening problem directory: '%s'.", dir_path);
		exit(-1);
    	}

	alloc_charlist(&charlist);
    	while ((dir = readdir(d)) != nullptr) {
        	charlist.array[charlist.n++] = strdup(dir->d_name);
		lmax = realloc_charlist(&charlist, &lmax);
    	}
    	closedir(d);
    	return charlist;
}

/* NOTE: This method may have issues dealing with large files */
inline Charlist
read_file(const char *file_path)
{
	Charlist charlist = {nullptr, 0};
	char *ln = nullptr;
    	size_t n = 0;               /* buf size, 0 use getline default  */
    	ssize_t nchr = 0;           /* number of chars actually read    */
    	size_t lmax = LMAX;         /* current array pointer allocation */
    	FILE *fp = nullptr;

	if (!(fp = fopen (file_path, "r"))) {
        	fprintf (stderr, "error: file open failed '%s'.", file_path);
        	exit(-1);
    	}

	alloc_charlist(&charlist);
    	while ((nchr = getline (&ln, &n, fp)) != -1)  /* Note:- ssize_t getline (char **ln, size_t *n, FILE *fp) */
    	{
        	while (nchr > 0 && (ln[nchr-1] == '\n' || ln[nchr-1] == '\r'))
            		ln[--nchr] = 0;     /* strip newline or carriage rtn    */

        	charlist.array[charlist.n++] = strdup (ln);
		lmax = realloc_charlist(&charlist, &lmax);
    	}

    	if (fp) fclose (fp);
    	if (ln) free (ln);
    	return charlist;
}

#endif // MCUTILS_HPP
