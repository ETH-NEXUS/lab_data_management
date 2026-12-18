export type KimaiProject = {
  id: number
  name: string
  comment?: string | null
  value?: string
  label?: string
  [key: string]: unknown
}

export type KimaiProjectsResponse = {
  projects?: KimaiProject[]
}

export type KimaiUpdateResponse = {
  success?: boolean
  [key: string]: unknown
}

export const KIMAI_PROJECTS_ENDPOINT = 'kimai/kimai_projects/'
export const getKimaiUpdateEndpoint = (projectId: number | string) => `kimai/update_kimai_info/${projectId}/`

export const KIMAI_PROJECTS_ERROR_MESSAGE = 'Failed to load Kimai projects.'
export const KIMAI_UPDATE_ERROR_MESSAGE = 'Failed to update Kimai information.'
