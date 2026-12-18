import type { Experiment } from '~/types/experiments'
import type { Plate } from '~/types/lab'

/**
 * Project model used in list/detail queries.
 *
 * Data example:
 * - `{ id: 5, name: 'Screening 2026', experiments: [{ id: 21, name: 'Dose response', project: 5, available_measurement_labels: [], details: { d: 384, project_id: 5, measurement_labels: [], measurement_timestamps: {}, stats: {}, overall_stats: {} }, plates: [] }], description: 'Primary screen', kimai_id: 42, kimai_notes: 'Synced from Kimai', plates: [] }`
 */
export type Project = {
  id: number
  name: string
  description?: string | null
  kimai_id?: number | null
  kimai_notes?: string | null
  created_at?: Date | string | null
  experiments: Experiment[]
  plates?: Plate[]
  [key: string]: unknown
}

export const PROJECTS_QUERY_KEY = ['projects'] as const
export const PROJECTS_ENDPOINT = 'projects/'
export const PROJECTS_ERROR_MESSAGE = 'Failed to load projects.'
export const PROJECT_ERROR_MESSAGE = 'Failed to load project.'
export const PROJECT_CREATE_ERROR_MESSAGE = 'Failed to create project.'
export const PROJECT_UPDATE_ERROR_MESSAGE = 'Failed to update project.'
export const PROJECT_MOVE_PLATES_ERROR_MESSAGE = 'Failed to move plates to experiment.'

export const getProjectQueryKey = (projectId: number | string) => ['project', String(projectId)] as const

export type ProjectPayload = {
  name?: string
  description?: string | null
}

/**
 * Request payload for creating a project.
 *
 * Accepted payload examples:
 * - `{ name: 'Screening 2026', kimai_id: 42, kimai_notes: 'Imported from Kimai' }`
 * - `{ name: 'Manual project', kimai_id: null, kimai_notes: null }`
 */
export type CreateProjectPayload = {
  name: string
  kimai_id?: number | null
  kimai_notes?: string | null
}

/**
 * Request payload for moving plates between experiments.
 *
 * Accepted payload examples:
 * - `{ plate_barcodes: ['A001', 'A002'], experiment_id: 21 }`
 * - `{ plate_barcodes: ['CTRL-01'], experiment_id: 7 }`
 */
export type MovePlatesPayload = {
  plate_barcodes: string[]
  experiment_id: number
}
